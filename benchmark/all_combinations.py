# SPDX-License-Identifier: MIT
"""Butler evaluation of ternary alloys for ALL combinations of the different
binary LIQUID descriptions (from unique_liquid.json).

For a ternary A-B-C, every combination (d_AB, d_AC, d_BC) of the unique
descriptions of the three binaries is evaluated. The ternary excess Gibbs energy
is assembled as the sum of the three binary Redlich-Kister terms (Muggianu
extrapolation, no ternary interaction parameters), i.e. exactly what pycalphad
computes for a database that contains these three binary descriptions and no
ternary parameters. Pure-element sigma(T) per entry from pure_reference.py.

Output: results_allcombos.csv (every combination, entry, temperature) and
allcombos_summary.csv (per system: n combinations, best/median/worst RMSE,
best combination).
"""
import os, sys, json, csv, itertools, warnings
import numpy as np
from sympy import diff, lambdify

warnings.filterwarnings("ignore")
from pycalphad import Database, Model, variables as v

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
from openlmpd.pure_reference import PureReference, is_usable
from openlmpd.data_loader import load_molar_volume
from openlmpd import analytical_mu
from openlmpd.solver import solve_butler

ST_PATH = OPENLMPD_JSON
MV_PATH = MOLAR_VOLUME_JSON
UNIQUE = os.path.join(RESULTS_DIR, "unique_liquid.json")
DATASETS = BINARY_TDB_DIR
TDB_DIR = MULTI_TDB_DIR
MULTI = {"COST507", "mc_ni_v2036", "mc_al_v2036-utf", "mc_fe_pycalphad"}
TEMPS = [0, 100, 200]
N_MAX = 3  # ternaries only (4+ components: combinatorial explosion, see summary)

_db_cache = {}


def load_db(name):
    if name not in _db_cache:
        path = os.path.join(TDB_DIR if name in MULTI else DATASETS, name + ".tdb")
        _db_cache[name] = Database(path)
    return _db_cache[name]


_pair_cache = {}


def pair_xs(name, a, b):
    """Symbolic binary excess Gibbs energy of LIQUID for pair a-b from database `name`."""
    key = (name, a, b)
    if name == "IDEAL":
        import sympy
        return sympy.Integer(0)
    if key not in _pair_cache:
        import sympy
        mod = Model(load_db(name), [a.upper(), b.upper()], "LIQUID")
        # pycalphad normalizes the binary excess energy by the sum of the site
        # fractions of the binary, (y_a + y_b). In a binary this is 1, but in a
        # multicomponent sum it would divide every pair term by (x_a + x_b) < 1.
        # Remove the normalization so that the sum of the pair terms is the
        # Muggianu extrapolation (correction of 2026-12-05).
        ya, yb = v.Y("LIQUID", 0, a.upper()), v.Y("LIQUID", 0, b.upper())
        num, den = sympy.fraction(sympy.together(mod.models["xsmix"]))
        if sympy.simplify(den - (ya + yb)) != 0 and sympy.simplify(den - 1) != 0:
            raise ValueError(f"unexpected normalization {den} for {name} {a}-{b}")
        _pair_cache[key] = sympy.expand(num) if den != 1 else num
    return _pair_cache[key]


class ExprDB:
    """Stand-in 'database' object: the solver only uses it as a cache key."""


def install_funcs(gE_sym, elements):
    """Build mu/gE functions from a symbolic G_E (same algebra as
    analytical_mu.build_mu_functions) and register them for solve_butler."""
    comps = [e.upper() for e in elements]
    N = len(comps)
    Y = [v.Y("LIQUID", 0, c) for c in comps]
    gE_sub = gE_sym.subs({Y[-1]: 1 - sum(Y[:-1])})
    dgE = [diff(gE_sub, y) for y in Y[:-1]]
    dot = sum(y * d for y, d in zip(Y[:-1], dgE))
    mu_exprs = [gE_sub + dgE[i] - dot if i < N - 1 else gE_sub - dot for i in range(N)]
    mu_f = [lambdify([v.T] + Y[:-1], e, "numpy") for e in mu_exprs]
    gE_f = lambdify([v.T] + Y[:-1], gE_sub, "numpy")

    def args(x, T):
        x = np.clip(np.asarray(x, float), 1e-300, 1.0); x = x / x.sum()
        return [float(T)] + [float(x[i]) for i in range(N - 1)]

    db = ExprDB()
    analytical_mu._factory_cache[analytical_mu._system_key(db, elements)] = {
        "comps": comps,
        "compute_mu": lambda x, T: np.array([float(f(*args(x, T))) for f in mu_f]),
        "compute_gE": lambda x, T: float(gE_f(*args(x, T))),
    }
    return db


def rmse(res):
    e = np.array([r["sigma_calc"] - r["sigma_exp"] for r in res])
    return float(np.sqrt(np.mean(e ** 2))) if len(e) else np.nan


def main():
    raw = json.load(open(ST_PATH))
    pref = PureReference(raw)
    mv = load_molar_volume(MV_PATH)
    uniq = json.load(open(UNIQUE))

    systems = {}
    for key, e in raw.items():
        if not is_usable(e):
            continue
        comps = e["composition"]["components"]
        if len(comps) != N_MAX:
            continue
        sn = tuple(sorted(c["element"] for c in comps))
        systems.setdefault(sn, []).append((key, e))

    out = open(os.path.join(RESULTS_DIR, "results_allcombos.csv"), "w", newline="")
    w = csv.writer(out)
    w.writerow(["system", "combo_id", "combo_desc", "entry_id", "pure_source", "dT", "T", "sigma_calc", "sigma_exp"])
    summary = []
    for sn, entries in sorted(systems.items()):
        label = "-".join(sn)
        if not all(el in pref.fallback and el in mv for el in sn):
            print(f"{label}: no pure-element or molar-volume data for all elements, skip")
            continue
        pairs = list(itertools.combinations(sn, 2))
        options = [uniq.get(f"{a}-{b}", []) for a, b in pairs]
        if any(not o for o in options):
            print(f"{label}: binary without liquid description, skip")
            continue
        combos = list(itertools.product(*[range(len(o)) for o in options]))
        print(f"{label}: {len(entries)} entries, {len(combos)} combinations")
        rm = []
        for ci, combo in enumerate(combos):
            names = [options[i][combo[i]]["representative"] for i in range(len(pairs))]
            desc = " + ".join(f"{a}-{b}={n}" for (a, b), n in zip(pairs, names))
            try:
                gE = sum(pair_xs(n, a, b) for (a, b), n in zip(pairs, names))
            except Exception as exc:
                print(f"  combo {ci}: {exc}")
                continue
            res, dbs = [], {}
            for key, e in entries:
                cs = e["composition"]["components"]
                els = [c["element"] for c in cs]
                x = [c["at"] / 100 for c in cs]
                ps, src = pref.for_entry(e, els)
                if tuple(els) not in dbs:
                    dbs[tuple(els)] = install_funcs(gE, els)
                db = dbs[tuple(els)]
                p = e["parameters"]
                for dT in TEMPS:
                    T = p["T_L"]["value"] + dT
                    try:
                        sc, _ = solve_butler(x, T, db, els, ps, mv)
                    except Exception:
                        continue
                    if np.isnan(sc):
                        continue
                    se = p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT
                    res.append({"sigma_calc": sc, "sigma_exp": se})
                    w.writerow([label, ci, desc, key, src, dT, f"{T:.1f}", f"{sc:.6f}", f"{se:.6f}"])
            rm.append((rmse(res), ci, desc, len(res)))
        rm = [r for r in rm if not np.isnan(r[0])]
        rm.sort()
        vals = [r[0] for r in rm]
        summary.append([label, len(entries), len(combos), f"{vals[0]:.5f}", f"{np.median(vals):.5f}",
                        f"{vals[-1]:.5f}", rm[0][2]])
        print(f"  best {vals[0]:.4f}  median {np.median(vals):.4f}  worst {vals[-1]:.4f}  ({rm[0][2]})")
    out.close()
    with open(os.path.join(RESULTS_DIR, "allcombos_summary.csv"), "w", newline="") as f:
        cw = csv.writer(f)
        cw.writerow(["system", "entries", "combinations", "rmse_best", "rmse_median", "rmse_worst", "best_combination"])
        cw.writerows(summary)


if __name__ == "__main__":
    main()
