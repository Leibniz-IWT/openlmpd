# SPDX-License-Identifier: MIT
"""Ternary alloys with complete multicomponent databases that contain ternary
interaction parameters for the system (COST507, MatCalc), evaluated with the same
analytical solver and pure-element rule as all other v0.8 results.
Output: results_ternarydb.csv (replaces results_step1.csv, which used the older
numerical solver and lost one Al-Nb-Ti point)."""
import os, sys, csv, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
from openlmpd.pure_reference import PureReference, is_usable
from openlmpd.data_loader import load_molar_volume
from openlmpd.solver import solve_butler
import all_combinations as ac
TERNARY_WITH_TERNARY = {
    ("Al", "Fe", "Si"): ["mc_ni_v2036", "mc_al_v2036-utf", "mc_fe_pycalphad"],
    ("Al", "Nb", "Ti"): ["mc_ni_v2036"],
    ("Al", "Ti", "V"): ["COST507"],
    ("Co", "Cu", "Fe"): ["mc_fe_pycalphad"],
    ("Cu", "Fe", "Ni"): ["mc_ni_v2036", "mc_fe_pycalphad"],
}
raw = json.load(open(OPENLMPD_JSON)); pr = PureReference(raw)
mv = load_molar_volume(MOLAR_VOLUME_JSON)
with open(os.path.join(RESULTS_DIR, "results_ternarydb.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["db_name", "system", "entry_id", "pure_source", "dT", "T", "sigma_calc", "sigma_exp"])
    for sn, dbs in TERNARY_WITH_TERNARY.items():
        for dbn in dbs:
            db = ac.load_db(dbn); err = []
            for k, e in raw.items():
                if not is_usable(e): continue
                cs = e["composition"]["components"]; els = [c["element"] for c in cs]
                if tuple(sorted(els)) != sn: continue
                ps, src = pr.for_entry(e, els); p = e["parameters"]
                for dT in (0, 100, 200):
                    T = p["T_L"]["value"] + dT
                    sc = solve_butler([c["at"] / 100 for c in cs], T, db, els, ps, mv)[0]
                    if np.isnan(sc): continue
                    se = p["sigma_L"]["value"] + p["sigma_T"]["value"] * dT
                    w.writerow([dbn, "-".join(sn), k, src, dT, f"{T:.1f}", f"{sc:.6f}", f"{se:.6f}"]); err.append(sc - se)
            print("-".join(sn), dbn, len(err), round(float(np.sqrt(np.mean(np.square(err)))), 4))
