# SPDX-License-Identifier: MIT
"""Ternary systems with pairs that have no binary data (Al-Fe-Si, Al-Nb-Ti, Al-Ta-Ti):
best combination when the pairs WITH binary data are fixed to their step-1 description
(best_database_per_system.csv) and only the pairs without binary data are free.
Reads results_allcombos.csv (no new calculation). Output: results/constrained_ternary.csv
Run from benchmark/: python paper_numbers/constrained_ternary.py"""
import os, csv, json, collections
import numpy as np
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
U = json.load(open(os.path.join(R, "unique_liquid.json")))
rep = {(p, m): g["representative"] for p, gs in U.items() for g in gs for m in g["members"]}
step1 = {r["system"]: rep.get((r["system"], r["best_database"]), r["best_database"])
         for r in csv.DictReader(open(os.path.join(R, "best_database_per_system.csv")))}
combos = collections.defaultdict(lambda: {"d": [], "e": []}); desc = {}
for r in csv.DictReader(open(os.path.join(R, "results_allcombos.csv"))):
    k = (r["system"], int(r["combo_id"])); desc[k] = r["combo_desc"]
    combos[k]["d"].append(float(r["sigma_calc"]) - float(r["sigma_exp"])); combos[k]["e"].append(float(r["sigma_exp"]))
def stat(v):
    d, e = np.array(v["d"]), np.array(v["e"]); return np.sqrt(np.mean(d**2)), 100*np.mean(abs(d)/e), len(d)
out = []
for system in ["Al-Fe-Si", "Al-Nb-Ti", "Al-Ta-Ti"]:
    ks = [k for k in combos if k[0] == system]
    allr = sorted((stat(combos[k]) + (desc[k],) for k in ks))
    fixed = None
    cons = []
    for k in ks:
        d = dict(part.split("=") for part in desc[k].split(" + "))
        if all(d[p] == step1[p] for p in d if p in step1):
            cons.append(stat(combos[k]) + (desc[k],))
    cons.sort()
    print(f"\n{system}: fixed {[p+'='+step1[p] for p in d if p in step1]}; {len(cons)} of {len(ks)} combinations")
    print("  unconstrained best: RMSE %.3f MAPE %.1f  %s" % (allr[0][0], allr[0][1], allr[0][3]))
    for i, c in enumerate(cons):
        print("  %2d RMSE %.3f MAPE %.1f  %s" % (i + 1, c[0], c[1], c[3]))
        out.append([system, i + 1, f"{c[0]:.4f}", f"{c[1]:.2f}", c[3]])
    out.append([system, "unconstrained best", f"{allr[0][0]:.4f}", f"{allr[0][1]:.2f}", allr[0][3]])
with open(os.path.join(R, "constrained_ternary.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["system", "rank", "rmse", "mape", "combination"]); w.writerows(out)
