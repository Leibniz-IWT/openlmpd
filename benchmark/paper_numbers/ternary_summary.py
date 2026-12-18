# SPDX-License-Identifier: MIT
"""Summary table of the ternary systems (paper table, 2026-12-05):
  best-of  the best-of set (select_bestof.py), evaluated as one multicomponent description
  B        best combination of ASSESSED binary descriptions for this ternary (results_allcombos.csv)
  C        each multicomponent database (COST507, mc_al, mc_fe, mc_ni) evaluated as a whole,
           flag T if it contains ternary LIQUID parameters for the system
  used     entry used for the system (best-of; Cu-Fe-Mo: mc_fe, see select_bestof.EXCEPTIONS)
Same pure-element rule, temperatures (T_L, +100, +200 K) and solver as the benchmark.
Run from benchmark/: python paper_numbers/ternary_summary.py   Output: results/ternary_summary.csv"""
import os, sys, csv, json, itertools, collections, warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.dirname(HERE)
sys.path.insert(0, B); sys.path.insert(0, os.path.dirname(B))
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, RESULTS_DIR
from openlmpd.pure_reference import PureReference, is_usable
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
import all_combinations as ac
from select_bestof import EXCEPTIONS

MULTI = ["COST507", "mc_al_v2036-utf", "mc_fe_pycalphad", "mc_ni_v2036"]
raw = json.load(open(OPENLMPD_JSON)); pref = PureReference(raw); mv = load_molar_volume(MOLAR_VOLUME_JSON)
U = json.load(open(os.path.join(RESULTS_DIR, "unique_liquid.json")))
ASSESSED = {p: {g["representative"] for g in gs if not g["ideal"]} for p, gs in U.items()}
bestof = {r["pair"]: r["selected"] for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "best_liquid_per_pair.csv")))}


def stat(d, e):
    d, e = np.array(d), np.array(e)
    return len(d), float(np.sqrt(np.mean(d ** 2))), float(100 * np.mean(np.abs(d) / e))


def evaluate(sn, db):
    d, e_ = [], []
    for k, e in sorted(raw.items()):
        if not is_usable(e): continue
        cs = e["composition"]["components"]; els = [c["element"] for c in cs]
        if tuple(sorted(els)) != sn: continue
        ps, _ = pref.for_entry(e, els); p = e["parameters"]; x = [c["at"] / 100 for c in cs]
        for dT in (0, 100, 200):
            sc = solve_butler(x, p["T_L"]["value"] + dT, db(els), els, ps, mv)[0]
            if np.isnan(sc): continue
            se = p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT
            d.append(sc - se); e_.append(se)
    return stat(d, e_)


def has_ternary(dbn, sn):
    db = ac.load_db(dbn); want = {s.upper() for s in sn}
    return any(p["phase_name"] == "LIQUID" and len(p["constituent_array"]) == 1
               and {s.name for s in p["constituent_array"][0]} == want for p in db._parameters.all())


combos = collections.defaultdict(lambda: [[], []]); desc = {}
for r in csv.DictReader(open(os.path.join(RESULTS_DIR, "results_allcombos.csv"))):
    k = (r["system"], int(r["combo_id"])); desc[k] = r["combo_desc"]
    combos[k][0].append(float(r["sigma_calc"]) - float(r["sigma_exp"])); combos[k][1].append(float(r["sigma_exp"]))

rows = []
for system in sorted({k[0] for k in combos}):
    sn = tuple(system.split("-")); pairs = [f"{a}-{b}" for a, b in itertools.combinations(sn, 2)]
    row = {"system": system}
    if all(p in bestof for p in pairs):
        def mk(els, pairs=pairs):
            return ac.install_funcs(sum(ac.pair_xs(bestof[p], *p.split("-")) for p in pairs), els)
        n, r_, m = evaluate(sn, mk)
        row.update(points=n, bestof_desc=" + ".join(f"{p}={bestof[p]}" for p in pairs),
                   bestof_rmse=f"{r_:.4f}", bestof_mape=f"{m:.2f}")
    else:
        row.update(points="", bestof_desc="pairs missing: " + ", ".join(p for p in pairs if p not in bestof),
                   bestof_rmse="", bestof_mape="")
    cand = []
    for k in combos:
        if k[0] != system: continue
        d = dict(q.split("=") for q in desc[k].split(" + "))
        if all(d[p] in ASSESSED[p] for p in pairs):
            n, r_, m = stat(*combos[k]); cand.append((r_, m, n, desc[k]))
    r_, m, n, dsc = min(cand)
    row.update(B_desc=dsc, B_rmse=f"{r_:.4f}", B_mape=f"{m:.2f}", B_n_combinations=len(cand))
    if not row["points"]: row["points"] = n
    for dbn in MULTI:
        db = ac.load_db(dbn)
        if not all(s.upper() in db.elements for s in sn):
            row[dbn] = "elements missing"; continue
        try:
            n, r_, m = evaluate(sn, lambda els, db=db: db)
            row[dbn] = "%.4f (%.2f %%)%s" % (r_, m, " T" if has_ternary(dbn, sn) else "")
        except Exception as ex:
            row[dbn] = "pycalphad error: %s" % type(ex).__name__
    row["used"] = EXCEPTIONS.get(system, "best-of")
    rows.append(row); print(row, flush=True)

with open(os.path.join(RESULTS_DIR, "ternary_summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
