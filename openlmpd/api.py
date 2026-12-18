# SPDX-License-Identifier: MIT
"""Simple interface to OpenLMPD.

Reading the database (needs only numpy and pandas):

    from openlmpd import api
    api.find("Surface Tension", system="Cu-Ni")      # list of entries
    api.table("Density", element="Fe", dT=(0, 100))  # pandas DataFrame, values at T_L, T_L+100 K
    api.value("Cu_Cu-5Sn_wt_Aziz_2016", 1400)        # property value at 1400 K

Surface tension of an alloy with the Butler equation (needs pycalphad 0.9.x):

    sigma, x_surface = api.alloy_surface_tension({"Al": 0.4, "Cu": 0.6}, 1300, "COST507")

The Butler calculation uses the unchanged modules of the OpenLMPD paper:
solver.py (Butler equation, any number of components), analytical_mu.py (partial excess
Gibbs energies from the TDB), pure_reference.py (choice of pure-element data) and
data_loader.py (molar volumes).

Units are those of the property files: surface tension N/m, density kg/m^3,
molar volume cm^3/mol, viscosity mPa s, temperature K.
"""
import json
import math
import os

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO, "data")
MANIFEST_JSON = os.path.join(DATA_DIR, "manifest.json")
BINARY_TDB_DIR = os.path.join(REPO, "tdb", "binary")
MULTI_TDB_DIR = os.path.join(REPO, "tdb", "multicomponent")
LIQUID_TDB_DIR = os.path.join(REPO, "tdb", "openlmpd_liquid")

R = 8.314  # J/(mol K)

UNITS = {
    "Surface Tension": "N/m",
    "Density": "kg/m^3",
    "Molar Volume": "cm^3/mol",
    "Viscosity": "mPa s",
}

_cache = {}


# ---------------------------------------------------------------- reading the database

def manifest():
    """Content of data/manifest.json (versions and file names of all property files)."""
    with open(MANIFEST_JSON, encoding="utf-8") as f:
        return json.load(f)


def load(prop):
    """All entries of one property ('Surface Tension', 'Density', 'Molar Volume',
    'Viscosity') as a dict {entry id: entry}. The file is taken from the manifest."""
    if prop not in _cache:
        files = {f["property"]: f["file"] for f in manifest()["files"]}
        if prop not in files:
            raise ValueError(f"unknown property {prop!r}, available: {sorted(files)}")
        with open(os.path.join(DATA_DIR, files[prop]), encoding="utf-8") as f:
            _cache[prop] = json.load(f)
    return _cache[prop]


def elements(entry):
    """Element symbols of an entry, in the order of the composition."""
    return [c["element"] for c in entry["composition"]["components"]]


def find(prop, system=None, element=None):
    """Entries of a property, optionally filtered.

    system   alloy system, e.g. 'Cu-Ni' or 'Ni-Cu-Fe' (order does not matter;
             exactly these elements), or a single element, e.g. 'Fe' (pure Fe only)
    element  all entries that contain this element
    """
    out = []
    want = set(system.split("-")) if system else None
    for e in load(prop).values():
        els = set(elements(e))
        if want is not None and els != want:
            continue
        if element is not None and element not in els:
            continue
        out.append(e)
    return out


def entry(entry_id, prop=None):
    """One entry by its id. Without prop, all property files are searched
    (the same id can exist in Density and Viscosity; then prop is required)."""
    props = [prop] if prop else list(UNITS)
    hits = [(p, load(p)[entry_id]) for p in props if entry_id in load(p)]
    if not hits:
        raise KeyError(entry_id)
    if len(hits) > 1:
        raise KeyError(f"{entry_id} exists for {[p for p, _ in hits]}; give prop=")
    return hits[0][1]


def value(e, T, prop=None):
    """Value of the property of entry e (entry dict or id) at temperature T (K, scalar or array).

    Linear correlations (surface tension, density), V(T) = V_L (1 + alpha_m (T - T_L))
    (molar volume) and Arrhenius correlations (viscosity) are evaluated. The Szyszkowski
    entry (Cu-S, surface tension as a function of the sulfur activity) has no single
    curve and raises ValueError.
    """
    if isinstance(e, str):
        e = entry(e, prop)
    p = {k: v["value"] for k, v in e["parameters"].items()}
    T = np.asarray(T, dtype=float)
    ctype = e["correlation_type"].split(":")[0].strip().lower()
    prop = e["property"]
    if prop == "Surface Tension" and ctype == "linear":
        return p["sigma_L"] + p["sigma_T"] * (T - p["T_L"])
    if prop == "Density" and ctype == "linear":
        return p["rho_L"] + p["rho_T"] * (T - p["T_L"])
    if prop == "Molar Volume" and ctype == "linear":
        return p["V_L"] * (1 + p["alpha_m"] * (T - p["T_L"]))
    if prop == "Viscosity" and ctype == "arrhenius":
        return p["eta_0"] * np.exp(p["E_A"] / (R * T))
    raise ValueError(f"{e['id']}: correlation '{e['correlation_type']}' is not a single "
                     "temperature curve; see the parameters and notes of the entry")


def label(e):
    """Short alloy name from the composition in at.%, e.g. 'Cu60Ni40'; pure elements by symbol.
    Uses the composition label of the entry for alloys with more than five elements
    (e.g. 'Hastelloy X') and where no numeric composition is given."""
    comps = e["composition"]["components"]
    if len(comps) == 1:
        return comps[0]["element"]
    if any(c.get("at") is None for c in comps) or len(comps) > 5:
        return e["composition"]["label"].split(" | ")[0]   # named alloys, e.g. 'Hastelloy X'
    return "".join(f"{c['element']}{round(c['at'], 1):g}" for c in comps)


def T_liquidus(e):
    """Liquidus temperature T_L of an entry in K (reference temperature of the correlation)."""
    return e["parameters"]["T_L"]["value"]


def value_above_liquidus(e, dT, prop=None):
    """Value at T = T_L + dT. Use this to compare different compositions: each alloy at the
    same distance from its own liquidus temperature."""
    if isinstance(e, str):
        e = entry(e, prop)
    return value(e, T_liquidus(e) + np.asarray(dT, dtype=float))


def T_range(e):
    """Measured temperature range (T_min, T_max) in K; None where not given."""
    p = e["parameters"]
    return p.get("T_min", {}).get("value"), p.get("T_max", {}).get("value")


def reference(e):
    """Short reference: 'Authors (year), journal, doi'."""
    r = e.get("reference", {})
    s = f"{r.get('authors', '')} ({r.get('year', '')}), {r.get('journal', '')}"
    if r.get("doi"):
        s += f", doi:{r['doi']}"
    return s


def table(prop, system=None, element=None, dT=None, T=None):
    """pandas DataFrame of the entries of a property (filters as in find()).

    Columns: id, alloy (short name in at.%), elements, label (composition label of the
    entry), T_L, the correlation parameters,
    T_min, T_max, method, reference.
    dT  temperature(s) above the liquidus, e.g. dT=(0, 100): columns with the value at
        T_L + dT of each entry. This is the recommended way to compare compositions.
    T   absolute temperature(s): columns with the value at T.
    Values outside T_min..T_max are extrapolations of the correlation.
    """
    import pandas as pd
    rows = []
    for e in find(prop, system, element):
        row = {"id": e["id"], "alloy": label(e), "elements": "-".join(elements(e)),
               "label": e["composition"]["label"]}
        for k, v in e["parameters"].items():
            row[k] = v["value"]
        row["method"] = (e.get("method") or {}).get("technique")
        row["reference"] = reference(e)
        for d in np.atleast_1d(dT) if dT is not None else []:
            col = f"at T_L+{d:g} K" if d else "at T_L"
            try:
                row[col] = float(value_above_liquidus(e, d))
            except (ValueError, TypeError):   # no single curve, or a parameter missing
                row[col] = None
        for t in np.atleast_1d(T) if T is not None else []:
            try:
                row[f"at {t:g} K"] = float(value(e, t))
            except (ValueError, TypeError):   # no single curve, or a parameter missing
                row[f"at {t:g} K"] = None
        rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Butler equation

def load_tdb(name):
    """pycalphad Database by name: a file in tdb/openlmpd_liquid (openlmpd_liquid_v1.0), tdb/multicomponent (COST507, mc_al_v2036-utf,
    mc_fe_pycalphad, mc_ni_v2036) or tdb/binary (e.g. AlCu-15Lia), or a path to a .tdb file."""
    import warnings
    from pycalphad import Database
    if os.path.isfile(name):
        path = name
    else:
        base = name[:-4] if name.endswith(".tdb") else name
        path = None
        for d in (LIQUID_TDB_DIR, MULTI_TDB_DIR, BINARY_TDB_DIR):
            if os.path.isfile(os.path.join(d, base + ".tdb")):
                path = os.path.join(d, base + ".tdb")
                break
        if path is None:
            raise FileNotFoundError(f"no database {name!r} in tdb/openlmpd_liquid, tdb/multicomponent or tdb/binary")
    key = ("tdb", path)
    if key not in _cache:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # MatCalc type definitions unknown to pycalphad
            _cache[key] = Database(path)
    return _cache[key]


def pure_element_data(els, entry_for_rule=None):
    """Pure-element surface tension {element: {sigma_L, sigma_T, T_L, source}} chosen with
    the rule of the OpenLMPD paper (pure_reference.py). With an OpenLMPD alloy entry, data
    from the same study or research group are preferred; without, the reference group
    (DLR Cologne) is used, and the median of all OpenLMPD entries for elements it did not
    measure."""
    from .pure_reference import PureReference
    if "pure" not in _cache:
        _cache["pure"] = PureReference(load("Surface Tension"))
    e = entry_for_rule or {"reference": {"authors": "", "year": None, "doi": ""}}
    data, level = _cache["pure"].for_entry(e, els)
    missing = [el for el in els if el not in data]
    if missing:
        raise ValueError(f"no pure-element surface tension in OpenLMPD for {missing}")
    return data, level


def molar_volume_data():
    """Molar volumes of the elements {element: {V_L, alpha_m, T_L}} from OpenLMPD,
    read with data_loader.py as in the paper."""
    from .data_loader import load_molar_volume
    if "mv" not in _cache:
        files = {f["property"]: f["file"] for f in manifest()["files"]}
        _cache["mv"] = load_molar_volume(os.path.join(DATA_DIR, files["Molar Volume"]))
    return _cache["mv"]


def alloy_surface_tension(composition, T, tdb, pure=None):
    """Surface tension of a liquid alloy with the Butler equation (solver.py).

    composition  {element: mole fraction}, e.g. {"Ni": 0.45, "Cu": 0.20, "Fe": 0.35};
                 normalised to 1. Any number of elements; the database must contain them all.
    T            temperature in K (scalar or array)
    tdb          database name (see load_tdb), path, or a pycalphad Database
    pure         pure-element data {element: {sigma_L, sigma_T, T_L}}, or an OpenLMPD alloy
                 entry (then the paper's rule picks data from the same study/group), or None
                 (reference group, see pure_element_data)

    Returns (sigma in N/m, surface mole fractions); for an array T, arrays of shape
    (n,) and (n, number of elements). NaN where the solver finds no solution.
    """
    from .solver import solve_butler
    els = list(composition)
    x = np.array([composition[e] for e in els], dtype=float)
    x = x / x.sum()
    db = load_tdb(tdb) if isinstance(tdb, str) else tdb
    if pure is None or "reference" in pure:
        pure, _ = pure_element_data(els, pure)
    mv = molar_volume_data()
    missing = [e for e in els if e not in mv]
    if missing:
        raise ValueError(f"no molar volume in OpenLMPD for {missing}")
    Ts = np.atleast_1d(np.asarray(T, dtype=float))
    sig = np.empty(len(Ts))
    xs = np.empty((len(Ts), len(els)))
    for i, t in enumerate(Ts):
        sig[i], xs[i] = solve_butler(x, t, db, els, pure, mv)
    if np.ndim(T) == 0:
        return float(sig[0]), xs[0]
    return sig, xs


def composition_of(e):
    """{element: mole fraction} of an OpenLMPD entry (from the at.% values)."""
    comps = e["composition"]["components"]
    if any(c.get("at") is None for c in comps):
        raise ValueError(f"{e['id']} has no numeric composition")
    return {c["element"]: c["at"] / 100 for c in comps}
