# SPDX-License-Identifier: MIT
"""All numbers of the paper that depend on the best-of procedure (2026-12-05).
Run from benchmark/: python paper_numbers/paper_numbers_bestof.py > results/paper_numbers_bestof.txt"""
import os, sys, csv, json, itertools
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
print("== Table: accuracy (binary: best-of per system; ternary/higher: best-of set, Cu-Fe-Mo: mc_fe)")
for name, f in [("Binary", lambda r: r["type"] == "binary"), ("Ternary", lambda r: r["type"] == "ternary"),
                ("  without Cu-Fe-Mo", lambda r: r["type"] == "ternary" and r["system"] != "Cu-Fe-Mo"),
                ("Four components", lambda r: r["type"] == "4-component"), ("Five components", lambda r: r["type"] == "5-component"),
                ("Overall", lambda r: True), ("Overall without Cu-Fe-Mo", lambda r: r["system"] != "Cu-Fe-Mo")]:
    n, rm, mp, r2 = stats([r for r in ev if f(r)]); print("%-26s %4d  RMSE %.3f  MAPE %.2f  R2 %.2f" % (name, n, rm, mp, r2))
for t in ["4-component", "5-component"]:
    rows = [r for r in ev if r["type"] == t]; print(t, rows[0]["entry_id"], "RMSE %.3f MAPE %.2f" % stats(rows)[1:3])
rb = json.load(open(os.path.join(RESULTS_DIR, "robustness_summary.json")))
print("\n== Table: binary strategies (MAPE / RMSE / n)")
for k, v in rb["strategies"].items():
    s = "%-30s n=%3d RMSE %.3f MAPE %.2f systems %d" % (k, v["n"], v["rmse"], v["mape"], v["systems"])
    if "best_same_points" in v:
        s += "  | best-of same points %.2f, ideal same points %.2f, no parameters for %s" % (v["best_same_points"]["mape"], v["ideal_same_points"]["mape"], v["no_parameters_for"])
    print(s)
print("\n== Table: binary systems (correlations, distinct descriptions, best-of, RMSE best-of, RMSE ideal)")
bd = {r["system"]: r for r in R("best_database_per_system.csv")}
for s, v in sorted(rb["per_system"].items()):
    print("%-6s n=%2d desc=%2d  %-18s best %.3f  median %s  ideal %.3f" % (s, v["correlations"], v["descriptions"], bd[s]["best_database"], v["rmse_best"], v["rmse_median_assessed"], v["rmse_ideal"]))
print("\n== pure-element rule control (MAPE): ", {k: {kk: vv["mape"] for kk, vv in v.items()} for k, v in rb["pure_rule_control"].items()})
print("   n points same study:", rb["pure_rule_control"]["same study"]["rule"]["n"])
# Sn alloy surface composition and missing-pair test, Vit106a missing pairs ideal
print("\n== Missing interactions in the multicomponent alloys (from bestof_multi_combinations.csv + direct calc)")
import all_combinations as ac
from openlmpd.pure_reference import PureReference
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
raw = json.load(open(OPENLMPD_JSON)); pref = PureReference(raw); mv = load_molar_volume(MOLAR_VOLUME_JSON)
best = {r["pair"]: r["selected"] for r in R("best_liquid_per_pair.csv")}
for key, missing in [("Ni_Ni85Cu5Fe5Sn5_Chang_2012", ["Fe-Sn", "Ni-Sn"]),
                     ("Zr_Vit106a_Terebenec_2026", ["Al-Ni", "Al-Zr", "Cu-Nb", "Nb-Ni", "Nb-Zr"])]:
    e = raw[key]; cs = e["composition"]["components"]; els = [c["element"] for c in cs]; x = [c["at"] / 100 for c in cs]
    ps, _ = pref.for_entry(e, els); p = e["parameters"]
    pairs = [f"{a}-{b}" for a, b in itertools.combinations(sorted(els), 2)]
    for lab, ov in [("best-of", {}), ("missing pairs ideal", {q: "IDEAL" for q in missing})]:
        db = ac.install_funcs(sum(ac.pair_xs(ov.get(q, best[q]), *q.split("-")) for q in pairs), els)
        d, ee = [], []
        for dT in (0, 100, 200):
            sc, xs = solve_butler(x, p["T_L"]["value"] + dT, db, els, ps, mv)
            se = p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT; d.append(sc - se); ee.append(se)
            if dT == 0:
                print(f"  {key} {lab}: sigma(T_L) {sc:.3f} (exp {se:.3f}), surface", {el: round(float(v), 2) for el, v in zip(els, xs)})
        print(f"     RMSE {np.sqrt(np.mean(np.square(d))):.3f}  MAPE {100*np.mean(np.abs(d)/np.array(ee)):.2f}")
mc = R("bestof_multi_combinations.csv")
for key in ["Ni_Ni85Cu5Fe5Sn5_Chang_2012", "Zr_Vit106a_Terebenec_2026"]:
    m = sorted(float(r["mape"]) for r in mc if r["entry"] == key)
    print(f"  {key}: {len(m)} combinations of assessed descriptions, MAPE best {m[0]:.2f} median {m[len(m)//2]:.2f} worst {m[-1]:.2f}")
