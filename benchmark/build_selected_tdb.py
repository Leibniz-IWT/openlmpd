# SPDX-License-Identifier: MIT
"""Write the selected set of binary LIQUID descriptions (best_liquid_per_pair.csv)
into one TDB file: openlmpd_liquid_selected.tdb.

For every pair, ALL binary LIQUID interaction parameters are copied from exactly one
source (the selected SGTE dataset, COST507 or MatCalc database); pairs selected as
ideal get no parameters. Pure-liquid Gibbs energies G(LIQUID,X) (SGTE unary data) are
copied from the first source in UNARY_ORDER that contains the element; they do not
enter the Butler calculation (only the excess Gibbs energy does), but make the file
complete. Function names that collide between sources with different expressions are
renamed. Only the LIQUID phase is written: the file is meant for surface tension
(Butler) calculations, not for phase diagrams.

Run with the benchmark environment (Python 3.9, pycalphad 0.9.2):
    python benchmark/build_selected_tdb.py
Outputs (benchmark/results/): openlmpd_liquid_selected.tdb, selected_tdb_sources.csv
"""
import os, sys, csv, re, datetime
import sympy
from pycalphad import Database, variables as v
from pycalphad.variables import Species

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from openlmpd.paths import BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR

MULTI = ["COST507", "mc_ni_v2036", "mc_fe_pycalphad", "mc_al_v2036-utf"]
UNARY_ORDER = MULTI  # then the selected binary datasets
OUT_TDB = os.path.join(RESULTS_DIR, "openlmpd_liquid_selected.tdb")
OUT_CSV = os.path.join(RESULTS_DIR, "selected_tdb_sources.csv")
BUILTIN = {"T", "P", "R"}

_cache = {}


def load(name):
    if name not in _cache:
        path = os.path.join(MULTI_TDB_DIR if name in MULTI else BINARY_TDB_DIR, name + ".tdb")
        _cache[name] = Database(path)
    return _cache[name]


def liquid_params(db, constituents):
    """LIQUID parameters whose (single-sublattice) constituent set equals `constituents`."""
    want = set(constituents)
    out = []
    for p in db._parameters.all():
        if p["phase_name"] != "LIQUID":
            continue
        ca = p["constituent_array"]
        if len(ca) != 1:
            raise ValueError("LIQUID with more than one sublattice")
        if {s.name for s in ca[0]} == want:
            out.append(p)
    return out


class Merger:
    def __init__(self):
        self.symbols = {}      # new name -> expression
        self.rename = {}       # (source, old name) -> new name

    def _resolve(self, src, name, db):
        key = (src, name)
        if key in self.rename:
            return self.rename[key]
        expr = db.symbols[name]
        expr = self.translate(src, expr, db)
        new = name
        i = 1
        while new in self.symbols and sympy.simplify(self.symbols[new] - expr) != 0:
            new = "%s%d" % (name[:7 - len(str(i))], i) if len(name) >= 7 else "%s%d" % (name, i)
            i += 1
        self.symbols[new] = expr
        self.rename[key] = new
        return new

    def translate(self, src, expr, db):
        subs = {}
        for s in expr.free_symbols:
            n = s.name
            if n in BUILTIN or isinstance(s, (v.StateVariable,)):
                continue
            if n in db.symbols:
                subs[s] = sympy.Symbol(self._resolve(src, n, db))
        return expr.xreplace(subs) if subs else expr


def main():
    rows = list(csv.DictReader(open(os.path.join(RESULTS_DIR, "best_liquid_per_pair.csv"))))
    rows = [r for r in rows if r["selected"]]
    elements = sorted({e.upper() for r in rows for e in r["pair"].split("-")})
    out = Database()
    out.elements = set(elements) | {"VA", "/-"}
    out.species = {Species(e) for e in out.elements}
    m = Merger()
    params = []
    log = []
    for r in rows:
        a, b = (e.upper() for e in r["pair"].split("-"))
        src = r["selected"]
        if src == "IDEAL":
            log.append([r["pair"], "IDEAL", r["identical_databases"], r["basis"], 0])
            continue
        db = load(src)
        ps = [p for p in liquid_params(db, (a, b)) if p["parameter_type"] in ("L", "G")]
        if not ps:
            raise RuntimeError(f"{r['pair']}: no LIQUID parameters in {src}")
        for p in ps:
            q = dict(p)
            q["parameter"] = m.translate(src, p["parameter"], db)
            q["constituent_array"] = (tuple(sorted((Species(s.name) for s in p["constituent_array"][0]),
                                                   key=lambda s: s.name)),)
            q["reference"] = re.sub(r"[^A-Za-z0-9]", "", src)[:16]
            params.append(q)
        log.append([r["pair"], src, r["identical_databases"], r["basis"], len(ps)])

    # pure liquids
    selected_bin = [r["selected"] for r in rows if r["selected"] not in MULTI and r["selected"] != "IDEAL"]
    unary_src = {}
    for el in elements:
        for src in UNARY_ORDER + selected_bin:
            db = load(src)
            ps = liquid_params(db, (el,))
            ps = [p for p in ps if p["parameter_type"] == "G"]
            if ps and el in db.elements:
                for p in ps:
                    q = dict(p)
                    q["parameter"] = m.translate(src, p["parameter"], db)
                    q["constituent_array"] = ((Species(el),),)
                    q["reference"] = re.sub(r"[^A-Za-z0-9]", "", src)[:16]
                    params.append(q)
                unary_src[el] = src
                # element reference data
                if hasattr(db, "refstates") and el in getattr(db, "refstates", {}):
                    out.refstates[el] = db.refstates[el]
                break
        else:
            raise RuntimeError(f"no pure LIQUID data for {el}")

    out.add_structure_entry("LIQUID", "LIQUID")
    out.add_phase("LIQUID", {}, [1.0])
    out.add_phase_constituents("LIQUID", [list(elements)])
    for name, expr in m.symbols.items():
        out.symbols[name] = expr
    for q in params:
        out._parameters.insert(q)

    stamp = datetime.date.today().isoformat()
    header = [
        "$ OpenLMPD selected set of binary LIQUID descriptions for Butler surface tension calculations",
        f"$ Generated {stamp} by benchmark/build_selected_tdb.py from best_liquid_per_pair.csv",
        "$ LIQUID phase only; NOT suitable for phase diagram calculations (no solid phases;",
        "$ pairs are taken from different, mutually not optimized assessments).",
        "$ Ternary and higher interactions: none (Muggianu extrapolation of the binaries).",
        "$ Only pairs selected against surface tension data are included; the ideal solution is",
        "$ never selected. Pairs that are missing are NOT ideal by intention: check that every pair",
        "$ of an alloy is described before using the file. Cu-Fe-Mo (miscibility gap): use MatCalc mc_fe.",
        "$ Reference code of each parameter = source database (SGTE dataset name, COST507 or MatCalc).",
        "$ Sources and licenses: see NOTICE.md and selected_tdb_sources.csv.",
        "$ Pure liquids (SGTE unary data) taken from: " + ", ".join(f"{e}:{s}" for e, s in sorted(unary_src.items())),
        "$",
        "$ Pair      Source                Basis of selection (RMSE in N/m on that basis)",
    ]
    for pair, src, _, basis, n in log:
        header.append("$ %-9s %-21s %s" % (pair, src, basis))
    out.to_file(OUT_TDB, fmt="tdb", if_exists="overwrite")
    body = open(OUT_TDB).read()
    open(OUT_TDB, "w").write("\n".join(header) + "\n$\n" + body)
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pair", "source", "identical_databases", "basis", "n_parameters"])
        w.writerows(log)
    print(f"{len(elements)} elements, {len(log)} pairs ({sum(1 for l in log if l[1] == 'IDEAL')} ideal), "
          f"{len(params)} parameters, {len(m.symbols)} functions -> {OUT_TDB}")


if __name__ == "__main__":
    main()
