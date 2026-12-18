# SPDX-License-Identifier: MIT
"""Find the truly different LIQUID descriptions per binary pair.

All candidate databases for a binary (binary datasets/ files and the multi-
component TDBs COST507, mc_ni, mc_al, mc_fe) are compared by their excess
Gibbs energy of the liquid, G_E(x, T), evaluated on a grid (x = 0.05..0.95,
T = 800..3000 K). Candidates whose G_E agrees everywhere within TOL J/mol are
one description. The Butler model only uses G_E of the liquid, so candidates
that agree in G_E give identical surface tensions.

The ideal liquid (G_E = 0) is always added as a candidate, named IDEAL; a
multi-component TDB without parameters for a pair belongs to that group.

Usage: python unique_liquid.py  -> unique_liquid.json, unique_liquid_summary.csv
"""
import os, sys, json, csv, warnings, itertools
import numpy as np
from sympy import lambdify

warnings.filterwarnings("ignore")
from pycalphad import Database, Model, variables as v

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
from openlmpd.pure_reference import is_usable

ST_PATH = OPENLMPD_JSON
DATASETS = BINARY_TDB_DIR
TDB_DIR = MULTI_TDB_DIR
MULTI = ["COST507", "mc_ni_v2036", "mc_al_v2036-utf", "mc_fe_pycalphad"]
TOL = 1.0  # J/mol
XS = np.linspace(0.05, 0.95, 10)
TS = np.array([800, 1200, 1600, 2000, 2500, 3000], float)


def dataset_index():
    """binary (sorted tuple) -> list of dataset paths, from the file name prefix (e.g. AlCu-15Lia)."""
    import re
    idx = {}
    for fn in sorted(os.listdir(DATASETS)):
        if not fn.endswith(".tdb"):
            continue
        m = re.match(r"([A-Z][a-z]?)([A-Z][a-z]?)-", fn)
        if not m:
            continue
        idx.setdefault(tuple(sorted(m.groups())), []).append(os.path.join(DATASETS, fn))
    return idx


def associate_species(path, a, b):
    """Liquid species other than the elements (associate/ionic models). Such
    liquids cannot be represented by the element-based Butler implementation."""
    import re
    t = open(path, errors="replace").read()
    m = re.search(r"CONST\w*\s+LIQUID\S*\s*:([^!]*)!", t, re.I)
    if not m:
        return []
    cons = [c.strip().rstrip("%").upper() for c in re.split(r"[,:\s]+", m.group(1)) if c.strip()]
    return [c for c in cons if c not in (a.upper(), b.upper(), "VA")]


def gE_grid(db, a, b):
    comps = [a.upper(), b.upper()]
    if not all(c in db.elements for c in comps) or "LIQUID" not in db.phases:
        return None
    mod = Model(db, comps, "LIQUID")
    expr = mod.models["xsmix"]
    ya, yb = v.Y("LIQUID", 0, comps[0]), v.Y("LIQUID", 0, comps[1])
    f = lambdify([v.T, ya, yb], expr, "numpy")
    out = np.array([[float(f(T, x, 1 - x)) for x in XS] for T in TS])
    return out


def main():
    raw = json.load(open(ST_PATH))
    binaries = set()
    for e in raw.values():
        if not is_usable(e):
            continue
        els = sorted({c["element"] for c in e["composition"]["components"]})
        if len(els) >= 2:
            binaries.update(itertools.combinations(els, 2))
    idx = dataset_index()
    multi = {}
    for name in MULTI:
        try:
            multi[name] = Database(os.path.join(TDB_DIR, name + ".tdb"))
        except Exception as exc:
            print("cannot load", name, exc)

    result, rows, excluded = {}, [], []
    for a, b in sorted(binaries):
        cands = []
        for name, db in multi.items():
            cands.append((name, db))
        for path in idx.get((a, b), []):
            assoc = associate_species(path, a, b)
            if assoc:
                print(f"  {a}-{b}: {os.path.basename(path)} excluded (associate liquid: {','.join(assoc)})")
                excluded.append([f"{a}-{b}", os.path.basename(path)[:-4], ",".join(assoc)])
                continue
            try:
                cands.append((os.path.basename(path)[:-4], Database(path)))
            except Exception as exc:
                print(f"  {a}-{b}: cannot load {os.path.basename(path)}: {str(exc)[:60]}")
        groups = []  # list of [grid, [names]]
        n_eval = 0
        for name, db in cands:
            try:
                g = gE_grid(db, a, b)
            except Exception as exc:
                print(f"  {a}-{b}: {name} failed: {str(exc)[:60]}")
                continue
            if g is None:
                continue
            # a multi-component TDB without parameters for this pair describes it as ideal
            n_eval += 1
            for grp in groups:
                if np.max(np.abs(grp[0] - g)) <= TOL:
                    grp[1].append(name)
                    break
            else:
                groups.append([g, [name]])
        # the ideal liquid is always a candidate (reference description)
        if not any(np.allclose(grp[0], 0.0, atol=TOL) for grp in groups):
            groups.append([np.zeros((len(TS), len(XS))), ["IDEAL"]])
        for grp in groups:
            if np.allclose(grp[0], 0.0, atol=TOL) and "IDEAL" not in grp[1]:
                grp[1].insert(0, "IDEAL")
        ideal = [grp[1] for grp in groups if np.allclose(grp[0], 0.0, atol=TOL)]
        result[f"{a}-{b}"] = [{"representative": grp[1][0], "members": grp[1],
                               "ideal": bool(np.allclose(grp[0], 0.0, atol=TOL))} for grp in groups]
        rows.append([f"{a}-{b}", n_eval, len(groups), "yes" if ideal else ""])
        print(f"{a}-{b}: {n_eval} candidates -> {len(groups)} different liquid descriptions")
    json.dump(result, open(os.path.join(RESULTS_DIR, "unique_liquid.json"), "w"), indent=1)
    with open(os.path.join(RESULTS_DIR, "unique_liquid_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["binary", "candidates_with_liquid", "unique_descriptions", "includes_ideal"])
        w.writerows(rows)
    with open(os.path.join(RESULTS_DIR, "excluded_associate_liquids.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["binary", "dataset", "liquid_species"])
        w.writerows(excluded)


if __name__ == "__main__":
    main()
