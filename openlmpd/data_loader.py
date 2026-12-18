# SPDX-License-Identifier: MIT
import json
import numpy as np
from pycalphad import Database


def _parse_unit_scale(unit_str):
    if not unit_str:
        return 1.0
    import re
    m = re.search(r"10\^\{?(-?\d+)\}?", unit_str)
    if m:
        return 10.0 ** int(m.group(1))
    m = re.search(r"10\^(-?\d+)", str(unit_str))
    if m:
        return 10.0 ** int(m.group(1))
    return 1.0


def load_molar_volume(path):
    with open(path) as f:
        raw = json.load(f)

    vol_data = {}
    for key, entry in raw.items():
        # "Molar Volume": molar_volume_v*.json (v0.12 on); "Density and Molar Volume": old molarvolume.json
        if entry.get("property") not in ("Molar Volume", "Density and Molar Volume"):
            continue
        for comp in entry["composition"]["components"]:
            elem = comp["element"]
        params = entry["parameters"]
        alpha_val = params["alpha_m"]["value"]
        if alpha_val is not None:
            alpha_scale = _parse_unit_scale(params["alpha_m"].get("unit", ""))
            alpha_val *= alpha_scale
        vol_data[elem] = {
            "V_L": params["V_L"]["value"],
            "alpha_m": alpha_val,
            "T_L": params["T_L"]["value"],
        }
    return vol_data


def load_surface_tension_data(path):
    with open(path) as f:
        raw = json.load(f)

    pure_sigma = {}
    exp_data = []

    for key, entry in raw.items():
        if entry.get("property") != "Surface Tension":
            continue
        comps = entry["composition"]["components"]
        elements = [c["element"] for c in comps]

        params = entry["parameters"]
        sigma_L = params["sigma_L"]["value"]
        sigma_T = params["sigma_T"]["value"]
        T_L = params["T_L"]["value"]

        if len(comps) == 1:
            pure_sigma[elements[0]] = {
                "sigma_L": sigma_L,
                "sigma_T": sigma_T,
                "T_L": T_L,
            }
        else:
            exp_data.append({
                "elements": elements,
                "at_fracs": [c["at"] / 100.0 for c in comps],
                "wt_fracs": [c["wt"] / 100.0 for c in comps],
                "sigma_L": sigma_L,
                "sigma_T": sigma_T,
                "T_L": T_L,
            })

    return pure_sigma, exp_data


def load_tdb(path):
    return Database(path)


def sigma_pure_at_T(sigma_params, T):
    sL = sigma_params["sigma_L"]
    sT = sigma_params["sigma_T"]
    TL = sigma_params["T_L"]
    return sL + sT * (T - TL)


def molar_volume_at_T(vol_params, T):
    V_L = vol_params["V_L"] * 1e-6
    alpha = vol_params["alpha_m"]
    T_L = vol_params["T_L"]
    return V_L * (1 + alpha * (T - T_L))
