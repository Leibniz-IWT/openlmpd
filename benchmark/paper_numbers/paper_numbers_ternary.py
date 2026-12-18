# SPDX-License-Identifier: MIT
"""Numbers for the paper text and tables that depend on ternary and higher alloys
(after the correction of the Muggianu extrapolation, 2026-12-05).
Run from benchmark/: python paper_numbers/paper_numbers_ternary.py"""
import os, sys, csv, json, collections, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.dirname(HERE)
sys.path.insert(0, B); sys.path.insert(0, os.path.dirname(B))
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, RESULTS_DIR
R = lambda f: list(csv.DictReader(open(os.path.join(RESULTS_DIR, f))))

def stats(rows):
    c = np.array([float(r["sigma_calc"]) for r in rows]); e = np.array([float(r["sigma_exp"]) for r in rows])
    d = c - e; r2 = 1 - np.sum(d**2) / np.sum((e - e.mean())**2)
    return len(d), np.sqrt(np.mean(d**2)), 100 * np.mean(abs(d) / e), r2

ev = R("evaluation_results.csv")
print("== Accuracy table")
cats = [("Binary", lambda r: r["type"] == "binary"), ("Ternary", lambda r: r["type"] == "ternary"),
        ("  without Cu-Fe-Mo", lambda r: r["type"] == "ternary" and r["system"] != "Cu-Fe-Mo"),
        ("Four", lambda r: r["type"] == "4-component"), ("Five", lambda r: r["type"] == "5-component"),
        ("Overall", lambda r: True)]
for name, f in cats:
    n, rm, mp, r2 = stats([r for r in ev if f(r)]); print("%-20s %4d %.3f %.1f %.2f" % (name, n, rm, mp, r2))
for t in ["4-component", "5-component"]:
    rows = [r for r in ev if r["type"] == t]; print(t, rows[0]["entry_id"], "%.3f N/m %.1f %%" % stats(rows)[1:3])

print("\n== Selected set vs best combination (ternary)")
summ = {r["system"]: r for r in R("allcombos_summary.csv")}
bs = collections.defaultdict(list)
for r in R("results_bestset.csv"):
    if r["type"] == "ternary": bs[r["system"]].append(r)
tdb = collections.defaultdict(lambda: collections.defaultdict(list))
for r in R("results_ternarydb.csv"):
    tdb[r["system"]][r.get("database", r.get("db", ""))].append(r)
for s, r in summ.items():
    sel = stats(bs[s])[1]; best, med, worst = float(r["rmse_best"]), float(r["rmse_median"]), float(r["rmse_worst"])
    t = {k: stats(v)[1] for k, v in tdb[s].items()}
    print("%-10s sel/best %.2f  worst/best %.2f  median %.4f  tern %s  tern/median %s" % (
        s, sel / best, worst / best, med, {k: round(x, 4) for k, x in t.items()},
        {k: round(x / med, 3) for k, x in t.items()}))

print("\n== Pair scores (pairs with data)")
for r in R("best_liquid_per_pair.csv"):
    if r["basis"].startswith("data"):
        print("%-6s %-18s %-45s %s" % (r["pair"], r["selected"], r["basis"][6:], r["score_rel"]))

print("\n== Ternary DBs (per database)")
import collections as _c
TD = _c.defaultdict(list)
for r in R("results_ternarydb.csv"):
    TD[(r["system"], r["db_name"])].append(r)
for (s, d), rows in sorted(TD.items()):
    med = float(summ[s]["rmse_median"]); rm = stats(rows)[1]
    print("%-10s %-18s %.4f  /median %.3f" % (s, d, rm, rm / med))

print("\n== Ni85Cu5Fe5Sn5: surface composition, selected set vs Fe-Sn and Ni-Sn ideal")
import all_combinations as ac
from openlmpd.pure_reference import PureReference
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
raw = json.load(open(OPENLMPD_JSON)); pref = PureReference(raw); mv = load_molar_volume(MOLAR_VOLUME_JSON)
best = {r["pair"]: r["selected"] for r in R("best_liquid_per_pair.csv")}
e = raw["Ni_Ni85Cu5Fe5Sn5_Chang_2012"]; cs = e["composition"]["components"]; els = [c["element"] for c in cs]
x = [c["at"] / 100 for c in cs]; ps, _ = pref.for_entry(e, els); T = e["parameters"]["T_L"]["value"]
pairs = [f"{a}-{b}" for a, b in itertools.combinations(sorted(els), 2)]
for label, ov in [("selected", {}), ("Fe-Sn, Ni-Sn ideal", {"Fe-Sn": "IDEAL", "Ni-Sn": "IDEAL"})]:
    gE = sum(ac.pair_xs(ov.get(p, best[p]), *p.split("-")) for p in pairs)
    db = ac.install_funcs(gE, els)
    sc, xs = solve_butler(x, T, db, els, ps, mv)
    print(label, "sigma(T_L) = %.3f N/m (exp %.3f)" % (sc, e["parameters"]["sigma_L"]["value"]),
          "surface:", {el: round(float(v), 3) for el, v in zip(els, xs)})
