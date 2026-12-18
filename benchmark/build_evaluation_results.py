# SPDX-License-Identifier: MIT
"""Step 7: evaluation_results.csv = binaries with the best description per system
(best_database_per_system.csv, sigma at T_L, T_L+100, T_L+200 K) + ternary/4/5-component results_bestset.csv."""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR

def build(calc, best, bestset):
    c = pd.read_csv(calc); b = pd.read_csv(best); s = pd.read_csv(bestset)
    c = c.merge(b[["system", "best_database"]], on="system")
    c = c[c.database == c.best_database]
    rows = []
    for _, r in c.iterrows():
        for dT in (0, 100, 200):
            rows.append(dict(type="binary", system=r.system, entry_id=r.entry_key, pure_source=r.pure_source, dT=dT,
                             T=float(r.T_L) + dT, sigma_calc=r[f"sigma_calc_{dT}"], sigma_exp=r[f"sigma_exp_{dT}"],
                             description=r.database))
    s = s.rename(columns={"set": "description"})
    return pd.concat([pd.DataFrame(rows), s[["type", "system", "entry_id", "pure_source", "dT", "T", "sigma_calc", "sigma_exp", "description"]]],
                     ignore_index=True)

if __name__ == "__main__":
    d = RESULTS_DIR
    out = build(f"{d}/all_calculations.csv", f"{d}/best_database_per_system.csv", f"{d}/results_bestset.csv")
    dst = os.path.join(d, "evaluation_results.csv")
    out.to_csv(dst, index=False); print(len(out), "rows ->", dst)
