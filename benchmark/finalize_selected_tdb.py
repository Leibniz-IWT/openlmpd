# SPDX-License-Identifier: MIT
"""Turn the TDB file written by build_selected_tdb.py into the released file
openlmpd_liquid_v1.0.tdb (format of the MatCalc open databases):

- header with version, purpose, publication, URL, editor, license, use notes, pair table
- reference code at every parameter (REF:<source>), REF:SGTE-unary for pure liquids
- missing upper temperature limits set to 6000 K
- list of references at the end of the file; SGTE datasets cite the original work and
  the SGTE collection (Hallstedt 2025); datasets without a published reference are given
  as unpublished work / report together with the SGTE collection

Input : results/openlmpd_liquid_selected.tdb, results/selected_tdb_sources.csv,
        tdb_references.bib (reference list of the manuscript, checked against Crossref)
Output: tdb/openlmpd_liquid/openlmpd_liquid_v1.0.tdb (released file)
"""
import csv, os, re, sys, unicodedata, datetime

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from openlmpd.paths import RESULTS_DIR, LIQUID_TDB_DIR

HERE = os.path.dirname(os.path.abspath(__file__))
IN_TDB = os.path.join(RESULTS_DIR, "openlmpd_liquid_selected.tdb")
OUT_TDB = os.path.join(LIQUID_TDB_DIR, "openlmpd_liquid_v1.0.tdb")
BIB = os.path.join(HERE, "tdb_references.bib")
VERSION = "1.0"
URL = "https://github.com/Leibniz-IWT/openlmpd"
TMAX = "6000.0"

# source name in selected_tdb_sources.csv -> key in tdb_references.bib
BIBKEY = {"AlCu-04Wit": "TDB:AgCu-04Wit-LB", "CoMo-99Dav-alt": "TDB:CoMo-99Dav",
          "COST507": "COST507", "mc_ni_v2036": "MatCalcDB"}
# SGTE datasets without a published reference (cited as Hallstedt 2025 in the paper)
NOREF = {"AlTa-90Kat": "U.R. Kattner, Al-Ta, unpublished work, 1990.",
         "CuFe-87Jan": "A. Jansson, Report TRITA-MAC 340, Royal Institute of Technology (KTH), Stockholm, 1987.",
         "TiV-90Sau": "N. Saunders, Report to NPL, contract No. 022805/10B, National Physical Laboratory, 1990."}
SGTE = "Hallstedt2025"
UNARY = ("A.T. Dinsdale, SGTE data for pure elements, Calphad 15 (1991) 317-425, "
         "doi:10.1016/0364-5916(91)90030-N.")
# element reference data (SER) from Dinsdale 1991, Calphad 15, 317-425, table "SGTE pure element
# transition data" (pp. 323-325): reference phase, atomic weight, H298-H0 (J/mol), S298 (J/mol/K)
SER = {"AG": ("FCC_A1", "107.8682", "5745.0", "42.55"), "AL": ("FCC_A1", "26.98154", "4540.0", "28.30"),
       "AU": ("FCC_A1", "196.9665", "6016.592", "47.4884"), "CO": ("HCP_A3", "58.9332", "4765.567", "30.0400"),
       "CU": ("FCC_A1", "63.546", "5004.0", "33.15"), "FE": ("BCC_A2", "55.847", "4489.0", "27.2797"),
       "MO": ("BCC_A2", "95.94", "4589.0", "28.56"), "NB": ("BCC_A2", "92.9064", "5220.0", "36.27"),
       "NI": ("FCC_A1", "58.69", "4787.0", "29.7955"), "PT": ("FCC_A1", "195.08", "5723.712", "41.6308"),
       "SI": ("DIAMOND_A4", "28.0855", "3217.0", "18.81"), "SN": ("BCT_A5", "118.69", "6323.0", "51.18"),
       "TA": ("BCC_A2", "180.9479", "5681.872", "41.4718"), "TI": ("HCP_A3", "47.88", "4824.0", "30.72"),
       "V": ("BCC_A2", "50.9415", "4507.0", "30.89"), "W": ("BCC_A2", "183.85", "4970.0", "32.6176"),
       "ZR": ("HCP_A3", "91.22", "5566.27", "39.1809")}
ACC = {r"\'": "", r'\"': "", r"\`": "", r"\v": "", r"\~": "", r"\^": ""}


def ascii(s):
    s = re.sub(r"\{\\AA\}", "A", s)
    s = re.sub(r"\\[\'\"`v~^]\s*\{?(\w)\}?", r"\1", s)
    s = s.replace("--", "-").replace("\\&", "&").replace("\\_", "_")
    s = re.sub(r"\\[a-zA-Z]+\s*", "", s).replace("{", "").replace("}", "")
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()


def parse_bib(path):
    out = {}
    for m in re.finditer(r"@(\w+)\{([^,]+),(.*?)\n\}", open(path, encoding="utf-8").read(), re.S):
        f = {"type": m.group(1).lower()}
        for fm in re.finditer(r"(\w+)\s*=\s*(\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}|\d+)", m.group(3)):
            v = fm.group(2)
            f[fm.group(1).lower()] = v[1:-1] if v.startswith("{") else v
        out[m.group(2).strip()] = f
    return out


def names(s):
    out = []
    for a in re.split(r"\s+and\s+", s):
        if "," in a:
            fam, giv = [x.strip() for x in a.split(",", 1)]
            out.append(f"{giv} {fam}".strip())
        else:
            out.append(a.strip())
    return ", ".join(ascii(x) for x in out)


def cite(e):
    if e["type"] == "misc":   # MatCalc
        return (f"{names(e['author'])}, {ascii(e['title'])}, {ascii(e['note'])}, "
                f"{e['howpublished'].replace(chr(92) + 'url{', '').rstrip('}')}.")
    if e["type"] == "book":   # COST 507
        return (f"{names(e['editor'])} (eds.), {ascii(e['title'])}, Vol. {e['volume']}, "
                f"{e['publisher']}, {e['address']}, {e['year']}.")
    s = f"{names(e['author'])}, {ascii(e['title'])}, {ascii(e['journal'])} {e['volume']} ({e['year']})"
    if e.get("pages"):
        s += " " + e["pages"].replace("--", "-")
    if e.get("doi"):
        s += f", doi:{e['doi']}"
    return s + "."


def wrap(text, first, indent, width=78):
    words, lines, cur = text.split(), [], first
    for w in words:
        if len(cur) + 1 + len(w) > width and cur.strip("$ "):
            lines.append(cur.rstrip())
            cur = indent
        cur += (" " if not cur.endswith(" ") else "") + w
    lines.append(cur.rstrip())
    return lines


def main():
    bib = parse_bib(BIB)
    rows = list(csv.DictReader(open(os.path.join(RESULTS_DIR, "selected_tdb_sources.csv"))))
    pair_ref = {}
    refs = {}            # code -> citation lines
    for r in rows:
        src = r["source"]
        code = "REF:" + src
        a, b = sorted(e.upper() for e in r["pair"].split("-"))
        pair_ref[(a, b)] = code
        if code in refs:
            refs[code][0].append(r["pair"])
            continue
        if src in NOREF:
            txt = NOREF[src] + f" Dataset {src} from the SGTE collection of binary datasets: " + cite(bib[SGTE])
        elif src in ("COST507", "mc_ni_v2036"):
            txt = cite(bib[BIBKEY[src]])
        else:
            txt = cite(bib[BIBKEY.get(src, "TDB:" + src)]) + \
                  f" Dataset {src} from the SGTE collection of binary datasets: " + cite(bib[SGTE])
        refs[code] = ([r["pair"]], txt)

    t = open(IN_TDB).read()
    body = t[t.index("ELEMENT "):]
    def ser(m):
        el = m.group(1)
        return f"ELEMENT {el} " + " ".join(SER[el]) + " !" if el in SER else m.group(0)
    body, n_el = re.subn(r"^ELEMENT (\S+) .*!$", ser, body, flags=re.M)
    n_lim = len(re.findall(r";\s*,\s*N", body))
    body = re.sub(r";\s*,\s*N", f"; {TMAX} N", body)

    def tag(m):
        p = m.group(0)
        name = re.match(r"PARAMETER\s+(\w)\(LIQUID,([A-Z,]+);", p)
        els = tuple(sorted(name.group(2).split(",")))
        code = "REF:SGTE-unary" if len(els) == 1 else pair_ref[els]
        return re.sub(r"N\s*!$", f"N {code} !", p)
    body, n_par = re.subn(r"PARAMETER[^!]*!", tag, body)
    assert ", N" not in body

    elements = sorted({e for k in pair_ref for e in k})
    today = datetime.date.today().isoformat()
    H = ["$" + "*" * 74, "$", f"$ openlmpd_liquid_v{VERSION}.tdb", "$",
         f"$ OpenLMPD liquid set, version {VERSION}, {today}", "$",
         f"$ LIQUID phase only, {len(elements)} elements, {len(pair_ref)} binary pairs. Selected binary",
         "$ descriptions of the liquid phase for surface tension calculations with",
         "$ the Butler equation. NOT suitable for phase diagram calculations (no solid",
         "$ phases; pairs come from different, mutually not optimized assessments).", "$",
         "$ Related publication: N. Ellendt, From Open Data to Predictive Surface",
         "$ Tension of Liquid Alloys: Benchmarking CALPHAD Descriptions with the",
         "$ Butler Equation (submitted 2026/12/21).",
         f"$ Data and code: {URL}", "$",
         "$ Editor: N. Ellendt", "$",
         "$ This database is made available under the Open Database License:",
         "$ http://opendatacommons.org/licenses/odbl/1.0/. Any rights in individual",
         "$ contents of the database are licensed under the Database Contents License:",
         "$ http://opendatacommons.org/licenses/dbcl/1.0/.",
         "$ The parameters are taken unchanged from the sources listed at the end of",
         "$ this file; please cite these sources together with this database.", "$",
         "$" + "#" * 74, "$", "$ Use:",
         "$ - Ternary and higher interactions: none (Muggianu extrapolation of the binaries).",
         "$ - The ideal solution is never selected. A missing pair is NOT ideal: check that",
         "$   every pair of an alloy is contained in this file before use.",
         "$ - Cu-Fe-Mo (liquid miscibility gap): use MatCalc mc_fe instead of this file.",
         "$ - The excess Gibbs energy of every pair is identical to its source.",
         "$ - Pure liquids: SGTE unary data (REF:SGTE-unary). Element reference data (SER):",
         "$   Dinsdale 1991, table of pure element transition data.", "$",
         "$ Elements: " + ", ".join(e.capitalize() for e in elements), "$",
         "$ Pair      Reference code              Selected on"]
    for r in rows:
        basis = r["basis"].replace("Zr_Vit106a_Terebenec_2026", "Vit106a").replace(
            "Ni_Ni85Cu5Fe5Sn5_Chang_2012", "Ni85Cu5Fe5Sn5")
        H.append("$ %-9s %-27s %s" % (r["pair"], "REF:" + r["source"], basis))
    H += ["$", "$ ... see list of references at the end of this file ...", "$",
          f"$ Written by benchmark/build_selected_tdb.py and finalize_selected_tdb.py",
          f"$ ({URL}).", "$" + "*" * 74, "", ""]
    R = ["", "", "$" + "*" * 74, "$", "$ List of references", "$", "$" + "*" * 74, "$"]
    R += wrap(UNARY, "$ %-24s %-7s " % ("REF:SGTE-unary", "unary"), "$" + " " * 34)
    for code, (pairs, txt) in refs.items():
        if len(pairs) > 1:
            txt += " Used for the pairs " + ", ".join(pairs) + "."
        R += wrap(txt, "$ %-24s %-7s " % (code, pairs[0] if len(pairs) == 1 else "several"), "$" + " " * 34)
    R.append("$")
    os.makedirs(LIQUID_TDB_DIR, exist_ok=True)
    open(OUT_TDB, "w").write("\n".join(H) + body.rstrip() + "\n" + "\n".join(R) + "\n")
    print(f"{n_par} parameters tagged, {n_lim} upper limits set to {TMAX} K, "
          f"{len(refs) + 1} references -> {OUT_TDB}")


if __name__ == "__main__":
    main()
