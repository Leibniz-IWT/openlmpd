# SPDX-License-Identifier: MIT
"""Open openlmpd_liquid_v1.0.tdb with pycalphad, report counts, run one test calculation and list warnings.
"""
import os, warnings, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from openlmpd.paths import LIQUID_TDB_DIR
warnings.simplefilter("always")
from pycalphad import Database, Model, calculate, variables as v
import pycalphad
f = os.path.join(LIQUID_TDB_DIR, "openlmpd_liquid_v1.0.tdb")
with warnings.catch_warnings(record=True) as w:
    db = Database(f)
    els = sorted(e for e in db.elements if e not in ("VA", "/-"))
    pairs = {tuple(sorted(c.name for c in p["constituent_array"][0])) for p in db._parameters.all()}
    refs = {p["reference"] for p in db._parameters.all()}
    m = Model(db, ["AL", "CU", "NI"], "LIQUID")
    r = calculate(db, ["AL", "CU", "NI"], "LIQUID", T=[1500, 2000], P=101325, N=1, pdens=20)
print("pycalphad", pycalphad.__version__, "| parameters", len(db._parameters), "| elements", len(els),
      "| binary pairs", sum(len(p) == 2 for p in pairs), "| unary", sum(len(p) == 1 for p in pairs),
      "| reference codes", len(refs), "| functions", len(db.symbols))
print("calculate Al-Cu-Ni:", r.GM.shape, "finite:", bool(abs(r.GM.values).max() < 1e7))
print("warnings:", [str(x.message)[:120] for x in w] or "none")
