# SPDX-License-Identifier: MIT
"""Best-of set of binary liquid descriptions (replaces select_best_liquid.py, 2026-12-05).

Rules (N. Ellendt, 2026-12-05):
1. Binary systems with data: the assessed description with the lowest RMSE against the
   binary data (best_database_per_system.csv, step 3). The ideal solution is never selected.
2. Ternary systems: pairs that are already in the set stay fixed; for pairs without binary
   data, every assessed description is combined (results_allcombos.csv) and the combination
   with the lowest RMSE against the ternary data is taken.
   Exception: Cu-Fe-Mo (liquid miscibility gap) is not used for the set; for this system the
   complete MatCalc mc_fe database is recommended (EXCEPTIONS).
3. Alloys with more components: pairs in the set stay fixed; all assessed descriptions of the
   remaining pairs are combined (full combinatorics) and the best combination is taken.
There is no general fallback: pairs that occur in no data set are not in the best-of set.

Outputs (results/): best_liquid_per_pair.csv (set), bestof_multi_combinations.csv,
results_bestset.csv (all ternary and higher alloys with the set; Cu-Fe-Mo with mc_fe).
"""
import os, sys, csv, json, itertools, collections, warnings
import numpy as np
from sympy import diff, lambdify
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, RESULTS_DIR
from openlmpd.pure_reference import PureReference, is_usable
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
from openlmpd import analytical_mu
from pycalphad import variables as v
import all_combinations as ac

TEMPS = [0, 100, 200]
EXCEPTIONS = {"Cu-Fe-Mo": "mc_fe_pycalphad"}
U = json.load(open(os.path.join(RESULTS_DIR, "unique_liquid.json")))
REP = {(p, m): g["representative"] for p, gs in U.items() for g in gs for m in g["members"]}
ASSESSED = {p: [g["representative"] for g in gs if not g["ideal"]] for p, gs in U.items()}
raw = json.load(open(OPENLMPD_JSON)); pref = PureReference(raw); mv = load_molar_volume(MOLAR_VOLUME_JSON)


def rmse_mape(d, e):
    d, e = np.array(d), np.array(e)
    return float(np.sqrt(np.mean(d ** 2))), float(100 * np.mean(np.abs(d) / e))


def contributions(expr, els):
    comps = [x.upper() for x in els]; N = len(comps)
    Y = [v.Y("LIQUID", 0, c) for c in comps]
    g = expr.subs({Y[-1]: 1 - sum(Y[:-1])})
    dg = [diff(g, y) for y in Y[:-1]]
    dot = sum(y * d for y, d in zip(Y[:-1], dg))
    mus = [g + dg[i] - dot if i < N - 1 else g - dot for i in range(N)]
    return [lambdify([v.T] + Y[:-1], m, "numpy") for m in mus], lambdify([v.T] + Y[:-1], g, "numpy")


class _DB:
    pass


def register(parts, els):
    N = len(els)
    def args(x, T):
        x = np.clip(np.asarray(x, float), 1e-300, 1.0); x = x / x.sum()
        return [float(T)] + [float(x[i]) for i in range(N - 1)]
    db = _DB()
    analytical_mu._factory_cache[analytical_mu._system_key(db, els)] = {
        "comps": [x.upper() for x in els],
        "compute_mu": lambda x, T: np.array([sum(float(p[0][i](*args(x, T))) for p in parts) for i in range(N)]),
        "compute_gE": lambda x, T: float(sum(float(p[1](*args(x, T))) for p in parts))}
    return db


def evaluate(e, els, db):
    cs = e["composition"]["components"]; x = [c["at"] / 100 for c in cs]
    ps, src = pref.for_entry(e, els); p = e["parameters"]; out = []
    for dT in TEMPS:
        T = p["T_L"]["value"] + dT
        sc = solve_butler(x, T, db, els, ps, mv)[0]
        out.append((dT, T, sc, p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT, src))
    return out


def main():
    rows = []
    best = {}
    # 1. binary
    for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "best_database_per_system.csv"))):
        s = r["system"]; d = REP.get((s, r["best_database"]), r["best_database"])
        best[s] = d
        rows.append([s, d, "; ".join(next(g["members"] for g in U[s] if g["representative"] == d)),
                     "binary data", f"{float(r['best_rmse']):.5f}"])
    # 2. ternary systems, pairs without binary data
    combos = collections.defaultdict(lambda: [[], []]); desc = {}
    for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "results_allcombos.csv"))):
        k = (r["system"], int(r["combo_id"])); desc[k] = dict(q.split("=") for q in r["combo_desc"].split(" + "))
        combos[k][0].append(float(r["sigma_calc"]) - float(r["sigma_exp"])); combos[k][1].append(float(r["sigma_exp"]))
    for system in sorted({k[0] for k in combos}):
        if system in EXCEPTIONS:
            continue
        pairs = [f"{a}-{b}" for a, b in itertools.combinations(system.split("-"), 2)]
        free = [p for p in pairs if p not in best]
        if not free:
            continue
        cand = []
        for k in combos:
            if k[0] != system: continue
            d = desc[k]
            if all(d[p] == best[p] for p in pairs if p in best) and all(d[p] in ASSESSED[p] for p in free):
                cand.append((rmse_mape(*combos[k])[0], k))
        rm, k = min(cand)
        for p in free:
            best[p] = desc[k][p]
            rows.append([p, desc[k][p], "; ".join(next(g["members"] for g in U[p] if g["representative"] == desc[k][p])),
                         f"ternary data: {system}", f"{rm:.5f}"])
    # 3. alloys with more components
    multi_rows = []
    for key, e in sorted(raw.items()):
        if not is_usable(e): continue
        cs = e["composition"]["components"]; els = [c["element"] for c in cs]
        if len(els) < 4: continue
        pairs = [f"{a}-{b}" for a, b in itertools.combinations(sorted(els), 2)]
        if not all(el in pref.fallback and el in mv for el in els):
            print(f"{key}: no pure-element or molar-volume data for all elements, skipped"); continue
        free = [p for p in pairs if p not in best]
        if not free: continue
        if any(not ASSESSED.get(p) for p in free):
            print(f"{key}: no assessed description for {[p for p in free if not ASSESSED.get(p)]}, skipped"); continue
        fixed = contributions(sum(ac.pair_xs(best[p], *p.split("-")) for p in pairs if p in best), els)
        part = {(p, d): contributions(ac.pair_xs(d, *p.split("-")), els) for p in free for d in ASSESSED[p]}
        res = []
        for combo in itertools.product(*[ASSESSED[p] for p in free]):
            db = register([fixed] + [part[(p, d)] for p, d in zip(free, combo)], els)
            ev = evaluate(e, els, db)
            rm, mp = rmse_mape([r[2] - r[3] for r in ev], [r[3] for r in ev])
            res.append((rm, mp, combo))
            multi_rows.append([key, " + ".join(f"{p}={d}" for p, d in zip(free, combo)), f"{rm:.5f}", f"{mp:.3f}"])
        rm, mp, combo = min(res)
        print(f"{key}: {len(res)} combinations, best RMSE {rm:.4f} ({mp:.2f} %)", flush=True)
        for p, d in zip(free, combo):
            best[p] = d
            rows.append([p, d, "; ".join(next(g["members"] for g in U[p] if g["representative"] == d)),
                         f"multicomponent alloy: {key}", f"{rm:.5f}"])
    with open(os.path.join(RESULTS_DIR, "best_liquid_per_pair.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pair", "selected", "identical_databases", "basis", "rmse_basis"])
        w.writerows(sorted(rows))
    with open(os.path.join(RESULTS_DIR, "bestof_multi_combinations.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["entry", "free_pairs", "rmse", "mape"]); w.writerows(multi_rows)
    print(f"best-of set: {len(best)} pairs")

    # evaluation of all ternary and higher alloys with the set (Cu-Fe-Mo: exception)
    with open(os.path.join(RESULTS_DIR, "results_bestset.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["type", "system", "entry_id", "pure_source", "dT", "T", "sigma_calc", "sigma_exp", "set"])
        for key, e in sorted(raw.items()):
            if not is_usable(e): continue
            cs = e["composition"]["components"]; els = [c["element"] for c in cs]
            if len(els) < 3: continue
            sn = "-".join(sorted(els)); pairs = [f"{a}-{b}" for a, b in itertools.combinations(sorted(els), 2)]
            if not all(el in pref.fallback and el in mv for el in els):
                continue
            if sn in EXCEPTIONS:
                db = ac.load_db(EXCEPTIONS[sn]); setdesc = f"{EXCEPTIONS[sn]} (complete database, exception)"
            else:
                if any(p not in best for p in pairs):
                    print(f"{key}: pairs not in set {[p for p in pairs if p not in best]}, skipped"); continue
                db = ac.install_funcs(sum(ac.pair_xs(best[p], *p.split("-")) for p in pairs), els)
                setdesc = " + ".join(f"{p}={best[p]}" for p in pairs)
            for dT, T, sc, se, src in evaluate(e, els, db):
                if np.isnan(sc): continue
                w.writerow([f"{len(els)}-component" if len(els) > 3 else "ternary", sn, key, src, dT,
                            f"{T:.1f}", f"{sc:.6f}", f"{se:.6f}", setdesc])


if __name__ == "__main__":
    main()
