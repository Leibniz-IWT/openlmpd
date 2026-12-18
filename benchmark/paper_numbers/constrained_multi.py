# SPDX-License-Identifier: MIT
"""Alloys with more than three components (Ni85Cu5Fe5Sn5, Vit106a):
pairs that are in the best-of set are fixed (step 1 binary + pairs chosen in the ternary
systems); for the pairs without any data every distinct description (SGTE, COST507, MatCalc,
ideal) is combined with every other (full combinatorics) and evaluated at T_L, +100, +200 K.
Since G_ex is a sum of pair terms, the chemical potentials are a sum of pair contributions:
each pair candidate is differentiated once and the contributions are added per combination.
Run from benchmark/: python paper_numbers/constrained_multi.py
Output: results/constrained_multi.csv"""
import os, sys, csv, json, itertools, warnings, time
import numpy as np
from sympy import diff, lambdify
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.dirname(HERE)
sys.path.insert(0, B); sys.path.insert(0, os.path.dirname(B))
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, RESULTS_DIR
from openlmpd.pure_reference import PureReference
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
from openlmpd import analytical_mu
from pycalphad import variables as v
import all_combinations as ac

ENTRIES = ["Ni_Ni85Cu5Fe5Sn5_Chang_2012", "Zr_Vit106a_Terebenec_2026"]
TERNARY_CHOICE = {"Al-Fe": "IDEAL", "Al-Nb": "AlNb-09Wit", "Nb-Ti": "COST507",
                  "Al-Ta": "AlTa-90Kat", "Ta-Ti": "COST507"}   # constrained_ternary.py
U = json.load(open(os.path.join(RESULTS_DIR, "unique_liquid.json")))
rep = {(p, m): g["representative"] for p, gs in U.items() for g in gs for m in g["members"]}
bestof = {r["system"]: rep.get((r["system"], r["best_database"]), r["best_database"])
          for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "best_database_per_system.csv")))}
bestof.update(TERNARY_CHOICE)
raw = json.load(open(OPENLMPD_JSON)); pref = PureReference(raw); mv = load_molar_volume(MOLAR_VOLUME_JSON)


def contributions(expr, els):
    """mu_i and G_ex functions of one pair term in the N-component liquid."""
    comps = [e.upper() for e in els]; N = len(comps)
    Y = [v.Y("LIQUID", 0, c) for c in comps]
    g = expr.subs({Y[-1]: 1 - sum(Y[:-1])})
    dg = [diff(g, y) for y in Y[:-1]]
    dot = sum(y * d for y, d in zip(Y[:-1], dg))
    mus = [g + dg[i] - dot if i < N - 1 else g - dot for i in range(N)]
    return ([lambdify([v.T] + Y[:-1], m, "numpy") for m in mus], lambdify([v.T] + Y[:-1], g, "numpy"))


class ComboDB:
    """cache key object for the solver"""


def register(parts, els):
    N = len(els)
    def args(x, T):
        x = np.clip(np.asarray(x, float), 1e-300, 1.0); x = x / x.sum()
        return [float(T)] + [float(x[i]) for i in range(N - 1)]
    db = ComboDB()
    analytical_mu._factory_cache[analytical_mu._system_key(db, els)] = {
        "comps": [e.upper() for e in els],
        "compute_mu": lambda x, T: np.array([sum(float(p[0][i](*args(x, T))) for p in parts) for i in range(N)]),
        "compute_gE": lambda x, T: float(sum(float(p[1](*args(x, T))) for p in parts)),
    }
    return db


rows = []
for key in ENTRIES:
    t0 = time.time()
    e = raw[key]; cs = e["composition"]["components"]; els = [c["element"] for c in cs]
    x = [c["at"] / 100 for c in cs]; ps, _ = pref.for_entry(e, els); p = e["parameters"]
    pairs = [f"{a}-{b}" for a, b in itertools.combinations(sorted(els), 2)]
    fixed = [q for q in pairs if q in bestof]; free = [q for q in pairs if q not in bestof]
    cand = {q: [g["representative"] for g in U[q]] for q in free}
    fixed_part = contributions(sum(ac.pair_xs(bestof[q], *q.split("-")) for q in fixed), els)
    part = {(q, d): contributions(ac.pair_xs(d, *q.split("-")), els) for q in free for d in cand[q]}
    combos = list(itertools.product(*[cand[q] for q in free]))
    print(f"{key}: fixed {[q + '=' + bestof[q] for q in fixed]}; free {free}; {len(combos)} combinations", flush=True)
    for ci, combo in enumerate(combos):
        db = register([fixed_part] + [part[(q, d)] for q, d in zip(free, combo)], els)
        d_, e_ = [], []
        for dT in (0, 100, 200):
            T = p["T_L"]["value"] + dT
            sc = solve_butler(x, T, db, els, ps, mv)[0]
            se = p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT
            d_.append(sc - se); e_.append(se)
        d_, e_ = np.array(d_), np.array(e_)
        rows.append([key, ci, " + ".join(f"{q}={d}" for q, d in zip(free, combo)),
                     f"{np.sqrt(np.mean(d_**2)):.5f}", f"{100*np.mean(abs(d_)/e_):.3f}"])
        if ci % 200 == 0:
            print(f"  {ci}/{len(combos)}  {time.time() - t0:.0f} s", flush=True)

with open(os.path.join(RESULTS_DIR, "constrained_multi.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["entry", "combo_id", "free_pairs", "rmse", "mape"]); w.writerows(rows)
for key in ENTRIES:
    r = sorted((float(x[3]), float(x[4]), x[2]) for x in rows if x[0] == key)
    print(f"\n{key}: {len(r)} combinations; RMSE best {r[0][0]:.3f} median {r[len(r)//2][0]:.3f} worst {r[-1][0]:.3f}")
    for i in range(min(10, len(r))):
        print("  %2d RMSE %.3f MAPE %.1f  %s" % (i + 1, *r[i]))
