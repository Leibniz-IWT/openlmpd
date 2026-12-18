# SPDX-License-Identifier: MIT
"""Add the ideal liquid (G_E = 0) as candidate 'IDEAL' for every binary entry,
then re-select the best description per binary system.

Updates all_calculations.csv (IDEAL rows appended), best_database_per_system.csv
and sigma_T_comparison.csv. Same per-entry pure-element data as evaluate_all.py.
"""
import os, sys, csv, json, collections, warnings
import numpy as np
import sympy

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
from openlmpd.pure_reference import PureReference
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
import all_combinations as ac

TEMPS = [0, 100, 200]


def main():
    raw = json.load(open(OPENLMPD_JSON))
    pref = PureReference(raw)
    mv = load_molar_volume(MOLAR_VOLUME_JSON)
    path = os.path.join(RESULTS_DIR, "all_calculations.csv")
    rows = [r for r in csv.DictReader(open(path)) if r["database"] != "IDEAL"]
    fields = list(rows[0].keys())
    done = set()
    new = []
    for r in rows:
        k = (r["system"], r["entry_key"])
        if k in done:
            continue
        done.add(k)
        e = raw[r["entry_key"]]
        e1, e2 = r["system"].split("-")
        x_A = float(r["x_A"])
        ps, src = pref.for_entry(e, [e1, e2])
        db = ac.install_funcs(sympy.Integer(0), [e1, e2])
        calcs = {}
        for dT in TEMPS:
            try:
                sc, _ = solve_butler([x_A, 1 - x_A], float(r["T_L"]) + dT, db, [e1, e2], ps, mv)
                calcs[dT] = sc if np.isfinite(sc) and sc >= 0 else None
            except Exception:
                calcs[dT] = None
        vals = [(dT, c) for dT, c in calcs.items() if c is not None]
        if len(vals) >= 2:
            sT, sL = np.polyfit([v[0] for v in vals], [v[1] for v in vals], 1)
        else:
            sT = sL = None
        nr = dict(r)
        nr.update({"database": "IDEAL", "db_type": "ideal",
                   "sigma_T_fit": f"{sT:.8f}" if sT is not None else "",
                   "sigma_L_fit": f"{sL:.8f}" if sL is not None else ""})
        for dT in TEMPS:
            nr[f"sigma_calc_{dT}"] = f"{calcs[dT]:.8f}" if calcs[dT] is not None else ""
        new.append(nr)
    rows += new
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    # re-select best per system (lowest RMSE over all entries and temperatures).
    # Only assessed descriptions are selected (decision of 2026-12-05): the ideal
    # solution, and multicomponent databases without parameters for the pair (which are
    # identical to it), stay in the results as reference but are never selected.
    U = json.load(open(os.path.join(RESULTS_DIR, "unique_liquid.json")))
    def assessed(s, db):
        return any(db in g["members"] and not g["ideal"] for g in U.get(s, []))
    err = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        for dT in TEMPS:
            c, x = r[f"sigma_calc_{dT}"], r[f"sigma_exp_{dT}"]
            if c and x:
                err[r["system"]][r["database"]].append(float(c) - float(x))
    best = {}
    with open(os.path.join(RESULTS_DIR, "best_database_per_system.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "best_database", "best_rmse", "ideal_rmse", "n_candidates"])
        for s in sorted(err):
            rm_all = sorted((float(np.sqrt(np.mean(np.square(v)))), db) for db, v in err[s].items())
            ideal = dict((db, r_) for r_, db in rm_all).get("IDEAL")
            rm = [x for x in rm_all if assessed(s, x[1])]
            best[s] = rm[0][1]
            w.writerow([s, rm[0][1], f"{rm[0][0]:.6f}", f"{ideal:.6f}" if ideal is not None else "", len(rm_all)])
    with open(os.path.join(RESULTS_DIR, "sigma_T_comparison.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "entry_key", "x_A", "sigma_T_exp", "sigma_T_best_db", "best_db"])
        for r in rows:
            if r["database"] == best[r["system"]] and r["sigma_T_fit"]:
                w.writerow([r["system"], r["entry_key"], r["x_A"], r["sigma_T_exp"], r["sigma_T_fit"], best[r["system"]]])
    print(f"added {len(new)} IDEAL rows")


if __name__ == "__main__":
    main()
