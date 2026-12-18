# SPDX-License-Identifier: MIT
"""Verify openlmpd_liquid_v1.0.tdb (written by build_selected_tdb.py + finalize_selected_tdb.py).
(1) For every pair: excess Gibbs energy of LIQUID from the merged file equals that of the
    source database on a grid (11 compositions x 6 temperatures, 800-3000 K).
(2) All ternary and higher alloys of results_bestset.csv are recalculated with the merged
    file as one multicomponent database; sigma must agree with results_bestset.csv.
Output: benchmark/results/selected_tdb_verification.txt
"""
import os, sys, csv, itertools
import numpy as np
from sympy import lambdify
from pycalphad import Database, Model, variables as v

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, RESULTS_DIR, LIQUID_TDB_DIR
from openlmpd.pure_reference import PureReference
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
import json
import all_combinations as ac

TDB = os.path.join(LIQUID_TDB_DIR, "openlmpd_liquid_v1.0.tdb")
merged = Database(TDB)
lines = []


def gex(db, a, b):
    if db is None:
        return lambda x, T: 0.0
    e = Model(db, [a, b], "LIQUID").models["xsmix"]
    ya, yb = v.Y("LIQUID", 0, a), v.Y("LIQUID", 0, b)
    f = lambdify([v.T, ya, yb], e, "numpy")
    return lambda x, T: float(f(T, x, 1 - x))


# (1) pairs
maxdev = 0.0
for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "selected_tdb_sources.csv"))):
    a, b = sorted(e.upper() for e in r["pair"].split("-"))
    src = None if r["source"] == "IDEAL" else ac.load_db(r["source"])
    f1, f2 = gex(merged, a, b), gex(src, a, b)
    d = max(abs(f1(x, T) - f2(x, T)) for x in np.linspace(0.05, 0.95, 11) for T in np.linspace(800, 3000, 6))
    maxdev = max(maxdev, d)
    if d > 1e-6:
        lines.append(f"PAIR MISMATCH {r['pair']} {r['source']}: {d:.3g} J/mol")
lines.append(f"(1) pairs: max |G_ex(merged) - G_ex(source)| = {maxdev:.3g} J/mol")

# (2) alloys
raw = json.load(open(OPENLMPD_JSON))
pref = PureReference(raw)
mv = load_molar_volume(MOLAR_VOLUME_JSON)
ref = [r for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "results_bestset.csv")))
       if "exception" not in r["set"]]   # Cu-Fe-Mo: complete database, not the TDB
cache = {}
devs = []
for row in ref:
    e = raw[row["entry_id"]]
    cs = e["composition"]["components"]
    els = [c["element"] for c in cs]
    key = tuple(sorted(els))
    if key not in cache:
        gE = Model(merged, [x.upper() for x in key], "LIQUID").models["xsmix"]
        cache[key] = gE
    db = ac.install_funcs(cache[key], els)
    ps, _ = pref.for_entry(e, els)
    x = [c["at"] / 100 for c in cs]
    sc, _ = solve_butler(x, float(row["T"]), db, els, ps, mv)
    devs.append(abs(sc - float(row["sigma_calc"])))
devs = np.array(devs)
lines.append(f"(2) alloys: {len(devs)} points, max |sigma(merged) - sigma(results_bestset)| = {devs.max():.3g} N/m")
open(os.path.join(RESULTS_DIR, "selected_tdb_verification.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
if "--detail" in sys.argv:
    for row, d in zip(ref, devs):
        if d > 1e-6: print(row["entry_id"], row["dT"], row["sigma_calc"], f"{d:.4f}", row["set"][:150])
if "--stats" in sys.argv:
    import collections
    S = collections.defaultdict(lambda: [[], [], []])
    for row, d in zip(ref, devs):
        pass
    # recompute merged sigma per row
    newv = []
    for row in ref:
        e = raw[row["entry_id"]]; cs = e["composition"]["components"]; els = [c["element"] for c in cs]
        db = ac.install_funcs(cache[tuple(sorted(els))], els); ps, _ = pref.for_entry(e, els)
        sc, _ = solve_butler([c["at"] / 100 for c in cs], float(row["T"]), db, els, ps, mv)
        se = float(row["sigma_exp"]); so = float(row["sigma_calc"])
        k = row["system"] if row["type"] == "ternary" else row["entry_id"]
        S[k][0].append(so - se); S[k][1].append(sc - se); S[k][2].append(se)
    allo, alln, alle = [], [], []
    print("%-28s %4s %8s %8s %7s %7s" % ("system", "n", "RMSEold", "RMSEnew", "MAPEold", "MAPEnew"))
    for k, (o, n_, e_) in sorted(S.items()):
        o, n_, e_ = map(np.array, (o, n_, e_))
        print("%-28s %4d %8.3f %8.3f %7.1f %7.1f" % (k, len(o), np.sqrt(np.mean(o**2)), np.sqrt(np.mean(n_**2)),
              100*np.mean(abs(o)/e_), 100*np.mean(abs(n_)/e_)))
        allo += list(o); alln += list(n_); alle += list(e_)
    o, n_, e_ = map(np.array, (allo, alln, alle))
    print("ALL %d RMSE %.3f -> %.3f, MAPE %.2f -> %.2f" % (len(o), np.sqrt(np.mean(o**2)), np.sqrt(np.mean(n_**2)), 100*np.mean(abs(o)/e_), 100*np.mean(abs(n_)/e_)))
