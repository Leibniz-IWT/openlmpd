# SPDX-License-Identifier: MIT
"""Check OpenLMPD property files against data/schema.json and a few rules the schema cannot express.

Run from the repository root:
    python data/validate.py                      # checks all files listed in data/manifest.json
    python data/validate.py path/to/file.json    # checks one property file
Needs the package jsonschema >= 4 (pip install jsonschema). Exit code 0 = valid, 1 = errors.
"""
import os, sys, json

HERE = os.path.dirname(os.path.abspath(__file__))
# measured quantity in raw_data for each property
VALUE_KEY = {"Surface Tension": "sigma", "Density": "rho", "Molar Volume": "V", "Viscosity": "eta"}

try:
    from jsonschema import Draft202012Validator
except ImportError:
    sys.exit("Please install jsonschema: pip install jsonschema")


def check_file(path, schema, prop=None):
    """Return the list of problems of one property file."""
    db = json.load(open(path, encoding="utf-8"))
    errors = []

    # 1. JSON schema
    for err in sorted(Draft202012Validator(schema).iter_errors(db), key=lambda e: list(e.path)):
        where = "/".join(str(p) for p in err.path) or "(root)"
        errors.append(f"schema: {where}: {err.message}")

    # 2. Consistency rules
    for key, e in db.items():
        if not isinstance(e, dict):
            continue
        if e.get("id") != key:
            errors.append(f"{key}: id field '{e.get('id')}' differs from key")
        comps = e.get("composition", {}).get("components", [])
        els = [c.get("element") for c in comps]
        if len(set(els)) != len(els):
            errors.append(f"{key}: element listed twice in composition")
        if sorted(e.get("alloy_system", "").split("-")) != sorted(els):
            errors.append(f"{key}: alloy_system '{e.get('alloy_system')}' does not match components {els}")
        if e.get("base_element") not in els:
            errors.append(f"{key}: base_element '{e.get('base_element')}' is not a component")
        at = [c.get("at") for c in comps]
        if all(isinstance(a, (int, float)) for a in at) and at:
            if abs(sum(at) - 100) > 0.5:
                errors.append(f"{key}: at.% sum to {sum(at):.2f}")
            top = max(at)
            if at.count(top) == 1 and e.get("base_element") != els[at.index(top)]:
                errors.append(f"{key}: base_element '{e.get('base_element')}' is not the main element '{els[at.index(top)]}'")
        wt = [c.get("wt") for c in comps]
        if all(isinstance(w, (int, float)) for w in wt) and wt and abs(sum(wt) - 100) > 0.5:
            errors.append(f"{key}: wt.% sum to {sum(wt):.2f}")
        p = e.get("parameters", {})
        tmin, tmax = p.get("T_min", {}).get("value"), p.get("T_max", {}).get("value")
        if isinstance(tmin, (int, float)) and isinstance(tmax, (int, float)) and tmin > tmax:
            errors.append(f"{key}: T_min > T_max")
        rd = e.get("raw_data", {})
        vk = VALUE_KEY.get(e.get("property"), "sigma")
        n = {k: len(rd.get(k, {}).get("values", [])) for k in ("T", vk)}
        if n["T"] != n[vk]:
            errors.append(f"{key}: raw_data T and {vk} have different lengths")
        if rd.get("available") and n["T"] == 0:
            errors.append(f"{key}: raw_data.available is true but no values are stored")
        ref = e.get("reference", {})
        ris = ref.get("ris") or ""
        import re as _re
        m = _re.search(r"^DO  - (\S+)", ris, _re.M)
        if m and ref.get("doi") and m.group(1).lower() != ref["doi"].lower():
            errors.append(f"{key}: DOI in the RIS record ({m.group(1)}) differs from the doi field ({ref['doi']})")
        m = _re.search(r"^TI  - (.*)$", ris, _re.M)
        if m and m.group(1).strip() != (ref.get("title") or "").strip():
            errors.append(f"{key}: title in the RIS record differs from the title field")
        if sum(1 for c in e.get("curator", []) if c.get("corresponding")) != 1:
            errors.append(f"{key}: exactly one curator must be corresponding")

    if prop is not None:
        for key, e in db.items():
            if isinstance(e, dict) and e.get("property") != prop:
                errors.append(f"{key}: property '{e.get('property')}' but the manifest lists the file as '{prop}'")
    return db, errors


schema = json.load(open(os.path.join(HERE, "schema.json"), encoding="utf-8"))
if len(sys.argv) > 1:
    jobs = [(sys.argv[1], None, None)]
else:
    manifest = json.load(open(os.path.join(HERE, "manifest.json"), encoding="utf-8"))
    jobs = [(os.path.join(HERE, f["file"]), f["property"], f.get("entries")) for f in manifest["files"]]

n_err = 0
for path, prop, n_expected in jobs:
    db, errors = check_file(path, schema, prop)
    if n_expected is not None and n_expected != len(db):
        errors.append(f"manifest lists {n_expected} entries, file has {len(db)}")
    print(f"{os.path.basename(path)}: {len(db)} entries checked" + (" - valid" if not errors else f" - {len(errors)} problem(s):"))
    for m in errors:
        print("  " + m)
    n_err += len(errors)
sys.exit(1 if n_err else 0)
