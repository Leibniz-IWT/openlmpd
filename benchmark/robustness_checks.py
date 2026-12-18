# SPDX-License-Identifier: MIT
"""Robustness checks for the binary Butler benchmark (OpenLMPD v0.8).

1. Leave-one-out: for every binary system with >= 2 correlations, the liquid
   description is selected on all other correlations and tested on the one left out.
2. Strategies: one description source for all systems (ideal solution, COST507,
   MatCalc mc_al / mc_fe / mc_ni), compared with the per-system best, the median
   assessed description and the worst candidate on the same points.
3. Controlled test of the pure-element rule: the same alloys and liquid descriptions
   evaluated with (a) the hierarchical rule, (b) the median of all OpenLMPD sources
   and (c) the reference group for every element.
Output: robustness_summary.json
"""
import os, sys, csv, json, collections, warnings
import numpy as np
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
T = ("0", "100", "200")
MULTI = ["COST507", "mc_al_v2036-utf", "mc_fe_pycalphad", "mc_ni_v2036"]
AC = list(csv.DictReader(open(os.path.join(RESULTS_DIR, "all_calculations.csv"))))
U = json.load(open(os.path.join(RESULTS_DIR, "unique_liquid.json")))
errs = lambda r: [float(r["sigma_calc_" + t]) - float(r["sigma_exp_" + t]) for t in T if r["sigma_calc_" + t]]
exps = lambda r: [float(r["sigma_exp_" + t]) for t in T if r["sigma_calc_" + t]]
rm = lambda v: float(np.sqrt(np.mean(np.square(v))))
def stat(e, x):
    e = np.array(e); x = np.array(x)
    return {"n": int(len(e)), "rmse": round(rm(e), 4), "mape": round(float(100 * np.mean(np.abs(e) / x)), 2)}
sysd = collections.defaultdict(lambda: collections.defaultdict(dict))
for r in AC: sysd[r["system"]][r["database"]][r["entry_key"]] = r
def db_rmse(dbs, d, keys=None):
    return rm(sum((errs(r) for k, r in dbs[d].items() if keys is None or k in keys), []))
def full(dbs):
    ent = {k for d in dbs.values() for k in d}
    return [d for d in dbs if set(dbs[d]) == ent], sorted(ent)
out = {}
# ---- 1. leave-one-out
le, lx, ie, ix, single = [], [], [], [], []
for s, dbs in sysd.items():
    cands, ent = full(dbs)
    if len(ent) < 2: single.append(s); continue
    b = min(cands, key=lambda d: db_rmse(dbs, d))
    for k in ent:
        ie += errs(dbs[b][k]); ix += exps(dbs[b][k])
        o = set(ent) - {k}
        bl = min(cands, key=lambda d: db_rmse(dbs, d, o))
        le += errs(dbs[bl][k]); lx += exps(dbs[bl][k])
out["loo"] = {"leave_one_out": stat(le, lx), "in_sample_same_systems": stat(ie, ix), "single_correlation_systems": sorted(single)}
# ---- 2. strategies
def strategy(pick, subset=None):
    e, x, n = [], [], 0
    for s, dbs in sysd.items():
        if subset is not None and s not in subset: continue
        d = pick(s, dbs)
        if d is None: continue
        n += 1
        for r in dbs[d].values(): e += errs(r); x += exps(r)
    return dict(stat(e, x), systems=n)
def assessed(s, db):
    """True if db has its own (non-ideal) liquid description for pair s; a multicomponent database
    without parameters for the pair is identical to the ideal solution and does not count as assessed."""
    return any(db in g["members"] and not g["ideal"] for g in U[s])
# best per system: assessed descriptions only (the ideal solution is a reference, never selected)
best = lambda s, dbs: min([d for d in full(dbs)[0] if assessed(s, d)], key=lambda d: db_rmse(dbs, d))
worst = lambda s, dbs: max(dbs, key=lambda d: db_rmse(dbs, d))
def assessed(s, db):
    """True if db has its own (non-ideal) liquid description for pair s; a multicomponent database
    without parameters for the pair is identical to the ideal solution and does not count as assessed."""
    return any(db in g["members"] and not g["ideal"] for g in U[s])
def median_assessed(s, dbs):
    c = sorted((db_rmse(dbs, d), d) for d in dbs if assessed(s, d))
    return c[len(c) // 2][1] if c else None
st = {"best per system": strategy(best), "median assessed description": strategy(median_assessed),
      "worst candidate": strategy(worst), "ideal solution": strategy(lambda s, dbs: "IDEAL")}
for nm in MULTI:
    sub = {s for s in sysd if nm in sysd[s]}
    st[nm] = dict(strategy(lambda s, dbs: nm, sub), best_same_points=strategy(best, sub),
                  ideal_same_points=strategy(lambda s, dbs: "IDEAL", sub),
                  no_parameters_for=sorted(s for s in sub if not assessed(s, nm)))
out["strategies"] = st
out["per_system"] = {s: {"correlations": len(full(dbs)[1]), "candidates": len(dbs), "descriptions": len(U[s]),
                         "best": best(s, dbs), "rmse_best": round(db_rmse(dbs, best(s, dbs)), 4),
                         "rmse_median_assessed": (round(float(np.median([db_rmse(dbs, d) for d in dbs if assessed(s, d)])), 4)
                                                 if any(assessed(s, d) for d in dbs) else None),
                         "rmse_ideal": round(db_rmse(dbs, "IDEAL"), 4)} for s, dbs in sorted(sysd.items())}
# ---- 3. pure-element rule, controlled
from openlmpd.pure_reference import PureReference, REFERENCE_GROUP
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
import all_combinations as ac
raw = json.load(open(OPENLMPD_JSON)); pr = PureReference(raw)
mv = load_molar_volume(MOLAR_VOLUME_JSON)
bestdb = {s: best(s, dbs) for s, dbs in sysd.items()}
res, seen = [], set()
for r in AC:
    if r["database"] != bestdb[r["system"]] or r["entry_key"] in seen: continue
    seen.add(r["entry_key"]); e = raw[r["entry_key"]]; a, b = r["system"].split("-"); xA = float(r["x_A"])
    db = ac.install_funcs(ac.pair_xs(bestdb[r["system"]], a, b), [a, b])
    ps, lab = pr.for_entry(e, [a, b])
    var = {"rule": ps, "median": {el: pr.fallback[el] for el in (a, b)},
           "reference": {el: pr.by_group[REFERENCE_GROUP].get(el, pr.fallback[el]) for el in (a, b)}}
    for dT in T:
        if not r["sigma_calc_" + dT]: continue
        row = {"label": lab, "exp": float(r["sigma_exp_" + dT])}
        for k, p in var.items(): row[k] = float(solve_butler([xA, 1 - xA], float(r["T_L"]) + int(dT), db, [a, b], p, mv)[0])
        res.append(row)
pc = {}
for lab in ["same study", "same group", "reference group", "fallback", "all"]:
    rows = [x for x in res if lab == "all" or x["label"] == lab]
    pc[lab] = {k: stat([x[k] - x["exp"] for x in rows], [x["exp"] for x in rows]) for k in ("rule", "median", "reference")}
out["pure_rule_control"] = pc
json.dump(out, open(os.path.join(RESULTS_DIR, "robustness_summary.json"), "w"), indent=1)
print(json.dumps({k: out[k] for k in ("loo", "strategies", "pure_rule_control")}, indent=1))
