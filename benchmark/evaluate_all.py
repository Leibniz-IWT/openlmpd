# SPDX-License-Identifier: MIT
"""Step 2: Butler surface tension of all binary alloys with every candidate database.

For every binary OpenLMPD entry (linear correlation, numeric composition) the surface
tension is calculated at T_L, T_L + 100 K and T_L + 200 K with every candidate liquid
description: each SGTE binary dataset of the pair (tdb/binary) and the multicomponent
databases COST507, mc_al, mc_fe and mc_ni (tdb/multicomponent). Pure-element values per
entry from openlmpd/pure_reference.py, molar volumes from data/molar_volume_v0_1.json.

Outputs (benchmark/results/): all_calculations.csv, best_database_per_system.csv,
sigma_T_comparison.csv, plot_data.json
"""
import json, os, re, sys, csv, itertools
import numpy as np
from collections import defaultdict
from pycalphad import Database

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repository root
from openlmpd.paths import OPENLMPD_JSON, MOLAR_VOLUME_JSON, BINARY_TDB_DIR, MULTI_TDB_DIR, RESULTS_DIR
from openlmpd.surface_tension import solve_butler_binary
from openlmpd.data_loader import load_molar_volume
from openlmpd.pure_reference import PureReference, is_usable
from unique_liquid import associate_species

OUT_DIR = RESULTS_DIR
ST_PATH = OPENLMPD_JSON
MV_PATH = MOLAR_VOLUME_JSON
DATASETS = BINARY_TDB_DIR
TDB_DIR = MULTI_TDB_DIR

MULTI_TDBS = {
    "COST507": os.path.join(TDB_DIR, "COST507.tdb"),
    "mc_ni_v2036": os.path.join(TDB_DIR, "mc_ni_v2036.tdb"),
    "mc_al_v2036-utf": os.path.join(TDB_DIR, "mc_al_v2036-utf.tdb"),
    "mc_fe_pycalphad": os.path.join(TDB_DIR, "mc_fe_pycalphad.tdb"),
}

TEMPS = [0, 100, 200]
DETAILED = []


def pure_sigma_from_openlmpd(raw):
    out = {}
    for entry in raw.values():
        if entry.get("property") != "Surface Tension":
            continue
        comps = entry["composition"]["components"]
        if len(comps) != 1:
            continue
        e = comps[0]["element"]
        p = entry["parameters"]
        out[e] = {"sigma_L": p["sigma_L"]["value"],
                   "sigma_T": p["sigma_T"]["value"],
                   "T_L": p["T_L"]["value"]}
    return out


def index_datasets(datasets_dir):
    idx = defaultdict(list)
    for fname in os.listdir(datasets_dir):
        if not fname.endswith(".tdb"):
            continue
        base = fname[:-4]
        parts = re.findall(r"[A-Z][a-z]?", base)
        if len(parts) >= 2:
            sn = tuple(sorted([parts[0], parts[1]]))
            idx[sn].append(os.path.join(datasets_dir, fname))
    return idx


def load_multi_tdbs():
    loaded = {}
    for name, path in MULTI_TDBS.items():
        try:
            db = Database(path)
        except Exception as e:
            print(f"  WARNING: could not load {name}: {e}")
            continue
        els = set()
        for e in db.elements:
            s = str(e).strip().upper()
            if s not in ("VA", "/-", "AR", ""):
                els.add(s)
        loaded[name] = {"db": db, "elements": els}
        print(f"  Loaded {name}: {len(els)} elements")
    return loaded


def calc_sigma_T_exp(entry, raw_openlmpd):
    p = entry["parameters"]
    if p.get("sigma_T") and p["sigma_T"].get("value") is not None:
        return p["sigma_T"]["value"]
    return None


def weighted_sigma_T(entry, pure_sigma):
    comps = entry["composition"]["components"]
    xA = comps[0]["at"] / 100.0
    xB = comps[1]["at"] / 100.0
    eA, eB = comps[0]["element"], comps[1]["element"]
    sT_A = pure_sigma.get(eA, {}).get("sigma_T", 0)
    sT_B = pure_sigma.get(eB, {}).get("sigma_T", 0)
    return xA * sT_A + xB * sT_B


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print("Loading OpenLMPD...")
    with open(ST_PATH) as f:
        raw_openlmpd = json.load(f)

    print("Loading pure element sigma...")
    pref = PureReference(raw_openlmpd)
    pure_sigma = pref.fallback  # elements with any pure data (per-entry values from pref.for_entry)
    print(f"  {len(pure_sigma)} elements: {sorted(pure_sigma.keys())}")

    print("Loading molar volume...")
    mv_data = load_molar_volume(MV_PATH)
    mv_els = set(mv_data.keys())

    print("Indexing datasets/ by binary system...")
    ds_idx = index_datasets(DATASETS)
    print(f"  {len(ds_idx)} binary systems indexed")

    print("Loading multi-element TDBs...")
    multi_tdbs = load_multi_tdbs()

    # Collect binary entries from OpenLMPD
    binary_systems = defaultdict(list)
    for key, entry in raw_openlmpd.items():
        if entry.get("property") != "Surface Tension":
            continue
        comps = entry["composition"]["components"]
        if len(comps) != 2 or not is_usable(entry):
            continue
        e1, e2 = comps[0]["element"], comps[1]["element"]
        if e1 == e2:
            continue
        sn = tuple(sorted([e1, e2]))
        binary_systems[sn].append((key, entry))

    print(f"\nFound {len(binary_systems)} binary systems with {sum(len(v) for v in binary_systems.values())} entries")

    # Prepare result containers
    all_results = []
    best_per_system = {}

    # For plot data
    plot_data = {
        "pure_elements": pure_sigma,
        "systems": [],
        "data": {},
    }

    for sn in sorted(binary_systems.keys()):
        e1, e2 = sn
        sys_label = f"{e1}-{e2}"
        print(f"\n{'='*60}")
        print(f"  {sys_label}")
        print(f"{'='*60}")

        # Check if both elements have pure sigma
        both_have_pure = e1 in pure_sigma and e2 in pure_sigma
        if not both_have_pure:
            missing = [e for e in sn if e not in pure_sigma]
            print(f"  SKIP: missing pure sigma for {missing}")
            continue

        # Both elements must have molar volume
        if e1 not in mv_els or e2 not in mv_els:
            print(f"  SKIP: missing molar volume for one element")
            continue

        entries = binary_systems[sn]
        vol = {e: mv_data[e] for e in sn}

        # Collect candidate databases
        candidates = []

        # Multi-element TDBs
        for name, info in multi_tdbs.items():
            if e1.upper() in info["elements"] and e2.upper() in info["elements"]:
                candidates.append((name, "tdb_multi", info["db"]))

        # Binary datasets
        for ds_path in ds_idx.get(sn, []):
            ds_name = os.path.splitext(os.path.basename(ds_path))[0]
            if associate_species(ds_path, e1, e2):
                print(f"  {ds_name}: associate liquid model, excluded")
                continue
            try:
                db = Database(ds_path)
            except Exception as exc:
                print(f"  WARNING: could not load {ds_name}: {exc}")
                continue
            candidates.append((ds_name, "tdb_binary", db))

        print(f"  Candidates: {[c[0] for c in candidates]}")

        if not candidates:
            print(f"  NO databases available for this system")
            continue

        # Evaluate each entry with each candidate at each temperature
        entry_results = []
        for key, entry in entries:
            comps = entry["composition"]["components"]
            comp_dict = {c["element"]: c["at"] / 100.0 for c in comps}
            x_A = comp_dict[e1]
            p = entry["parameters"]
            T_L = p["T_L"]["value"]
            sigma_exp_L = p["sigma_L"]["value"]

            ps, pure_src = pref.for_entry(entry, [e1, e2])

            # Experimental sigma_T
            sT_exp = calc_sigma_T_exp(entry, raw_openlmpd)
            if sT_exp is None:
                sT_exp = weighted_sigma_T(entry, ps)

            # Experimental sigma at higher temperatures
            sigma_exp = {}
            for dT in TEMPS:
                val = sigma_exp_L + sT_exp * dT
                sigma_exp[dT] = val if val >= 0 else None

            temps = [T_L + dT for dT in TEMPS]

            db_calcs = {}
            for db_name, db_type, db in candidates:
                calcs = {}
                failed = False
                for dT, T in zip(TEMPS, temps):
                    try:
                        sc, _ = solve_butler_binary(x_A, T, db, [e1, e2], ps, vol)
                        calcs[dT] = sc if sc >= 0 else None
                    except Exception:
                        calcs[dT] = None
                        failed = True
                if not failed and any(v is not None for v in calcs.values()):
                    db_calcs[db_name] = calcs

            if not db_calcs:
                print(f"    WARNING: no successful calculations for {key}")
                continue

            # Linear fit sigma = sigma_L + sigma_T * (T - T_L) for each DB
            db_fits = {}
            for db_name, calcs in db_calcs.items():
                vals = [(dT, calcs[dT]) for dT in TEMPS if calcs[dT] is not None]
                if len(vals) >= 2:
                    dTs = np.array([v[0] for v in vals])
                    s_vals = np.array([v[1] for v in vals])
                    coeffs = np.polyfit(dTs, s_vals, 1)
                    sigma_L_fit = coeffs[1]
                    sigma_T_fit = coeffs[0]
                elif len(vals) == 1:
                    sigma_L_fit = vals[0][1]
                    sigma_T_fit = 0.0
                else:
                    sigma_L_fit = None
                    sigma_T_fit = None
                db_fits[db_name] = {"sigma_L": sigma_L_fit, "sigma_T": sigma_T_fit}

            db_types = {c[0]: c[1] for c in candidates}
            for db_name, calcs in db_calcs.items():
                DETAILED.append({"system": sys_label, "key": key, "x_A": x_A, "T_L": T_L,
                                 "db": db_name, "db_type": db_types.get(db_name, ""),
                                 "sT_fit": db_fits[db_name]["sigma_T"], "sL_fit": db_fits[db_name]["sigma_L"],
                                 "sT_exp": sT_exp, "calcs": calcs, "sL_exp": sigma_exp_L,
                                 "pure_source": pure_src})
            entry_results.append({
                "key": key,
                "pure_source": pure_src,
                "x_A": x_A,
                "T_L": T_L,
                "sigma_exp_L": sigma_exp_L,
                "sigma_T_exp": sT_exp,
                "sigma_exp": sigma_exp,
                "temps": temps,
                "db_calcs": db_calcs,
                "db_fits": db_fits,
            })

        if not entry_results:
            print(f"  No successful evaluations")
            continue

        # Compute RMSE per database across all entries and temperatures
        db_rmse = defaultdict(list)
        for er in entry_results:
            for db_name, calcs in er["db_calcs"].items():
                for dT in TEMPS:
                    se = er["sigma_exp"].get(dT)
                    sc = calcs.get(dT)
                    if se is not None and sc is not None:
                        db_rmse[db_name].append((sc - se) ** 2)

        db_rmses = {}
        for db_name, sqerrs in db_rmse.items():
            if sqerrs:
                db_rmses[db_name] = np.sqrt(np.mean(sqerrs))

        if not db_rmses:
            print(f"  No valid RMSE scores")
            continue

        best_db = min(db_rmses, key=db_rmses.get)
        best_rmse = db_rmses[best_db]

        print(f"  Best DB: {best_db}  (RMSE={best_rmse:.6f})")
        for db_name, rmse in sorted(db_rmses.items(), key=lambda x: x[1]):
            print(f"    {db_name:>30}: RMSE={rmse:.6f}")

        best_per_system[sys_label] = {
            "best_db": best_db,
            "best_rmse": round(best_rmse, 6),
            "all_rmses": {k: round(v, 6) for k, v in sorted(db_rmses.items(), key=lambda x: x[1])},
        }

        # Build plot data
        sys_entries = []
        for er in entry_results:
            sc_best = er["db_calcs"].get(best_db, {})
            # Compute min/max across all DBs (excluding outliers with RMSE > 10*best_rmse or > 10 N/m)
            outlier_db_limit = max(10 * best_rmse, 5.0)
            good_dbs_for_minmax = {dbn for dbn, r in db_rmses.items() if r < outlier_db_limit}
            sigma_min = {}
            sigma_max = {}
            for dT in TEMPS:
                vals = [calcs[dT] for dbn, calcs in er["db_calcs"].items()
                        if dbn in good_dbs_for_minmax and calcs.get(dT) is not None]
                if vals:
                    sigma_min[dT] = min(vals)
                    sigma_max[dT] = max(vals)
                else:
                    sigma_min[dT] = None
                    sigma_max[dT] = None

            sys_entries.append({
                "key": er["key"],
                "x_A": er["x_A"],
                "T_L": er["T_L"],
                "temps": er["temps"],
                "sigma_exp": [er["sigma_exp"].get(dT) for dT in TEMPS],
                "sigma_exp_L": er["sigma_exp_L"],
                "sigma_T_exp": er["sigma_T_exp"],
                "sigma_best": [sc_best.get(dT) for dT in TEMPS],
                "sigma_min": [sigma_min.get(dT) for dT in TEMPS],
                "sigma_max": [sigma_max.get(dT) for dT in TEMPS],
                "sigma_T_best": er["db_fits"].get(best_db, {}).get("sigma_T"),
            })

        plot_data["systems"].append(sys_label)
        plot_data["data"][sys_label] = {
            "best_database": best_db,
            "best_rmse": round(best_rmse, 6),
            "candidate_databases": list(db_rmses.keys()),
            "entries": sys_entries,
        }

    # ─── Save outputs ───
    print(f"\n{'='*60}")
    print(f"  SAVING OUTPUTS")
    print(f"{'='*60}")

    # CSV: all_calculations
    csv_path = os.path.join(OUT_DIR, "all_calculations.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "entry_key", "x_A", "T_L", "database",
                     "sigma_T_db", "sigma_L_db",
                     "sigma_T_exp",
                     "sigma_calc_0", "sigma_calc_100", "sigma_calc_200",
                     "sigma_exp_0", "sigma_exp_100", "sigma_exp_200"])
        for sn in sorted(binary_systems.keys()):
            e1, e2 = sn
            sys_label = f"{e1}-{e2}"
            if sys_label not in plot_data["data"]:
                continue
            pd_sys = plot_data["data"][sys_label]
            for er in pd_sys["entries"]:
                for db_name in pd_sys["candidate_databases"]:
                    # Find this entry's db_calcs (need to rebuild from entry_results)
                    pass
    # Actually, let's write it from the all_results list in a second pass
    # For now, write a simpler version

    # CSV: best per system
    best_csv = os.path.join(OUT_DIR, "best_database_per_system.csv")
    with open(best_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "best_database", "best_rmse"] + [f"db{i}" for i in range(10)])
        for sl, info in sorted(best_per_system.items()):
            all_dbs = list(info["all_rmses"].keys())
            all_rms = [str(info["all_rmses"][d]) for d in all_dbs]
            row = [sl, info["best_db"], info["best_rmse"]] + all_rms
            w.writerow(row)

    # CSV: sigma_T comparison
    st_csv = os.path.join(OUT_DIR, "sigma_T_comparison.csv")
    with open(st_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "entry_key", "x_A", "sigma_T_exp", "sigma_T_best_db", "best_db"])
        for sl, pd_sys in sorted(plot_data["data"].items()):
            for er in pd_sys["entries"]:
                w.writerow([sl, er["key"], er["x_A"],
                           er["sigma_T_exp"],
                           er["sigma_T_best"],
                           pd_sys["best_database"]])

    # JSON: plot data
    plot_json = os.path.join(OUT_DIR, "plot_data.json")
    with open(plot_json, "w") as f:
        json.dump(plot_data, f, indent=2)

    # Summary table
    print(f"\n{'System':>8}  {'Best DB':>25}  {'RMSE':>8}  {'N DBs':>6}  {'N Entries':>10}")
    print("-" * 65)
    for sys_label in sorted(plot_data["data"].keys()):
        pd_sys = plot_data["data"][sys_label]
        n_dbs = len(pd_sys["candidate_databases"])
        n_ent = len(pd_sys["entries"])
        print(f"{sys_label:>8}  {pd_sys['best_database']:>25}  {pd_sys['best_rmse']:>8.4f}  {n_dbs:>6}  {n_ent:>10}")

    # Detailed all_calculations.csv, written from the first pass (same per-entry
    # pure-element values as used for the database selection)
    csv2_path = os.path.join(OUT_DIR, "all_calculations.csv")
    with open(csv2_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "entry_key", "x_A", "T_L",
                     "database", "db_type",
                     "sigma_T_fit", "sigma_L_fit",
                     "sigma_T_exp",
                     "sigma_calc_0", "sigma_calc_100", "sigma_calc_200",
                     "sigma_exp_0", "sigma_exp_100", "sigma_exp_200", "pure_source"])
        r8 = lambda v: round(v, 8) if v is not None else ""
        for row in DETAILED:
            w.writerow([row["system"], row["key"], round(row["x_A"], 6), row["T_L"],
                        row["db"], row["db_type"], r8(row["sT_fit"]), r8(row["sL_fit"]),
                        r8(row["sT_exp"]), r8(row["calcs"].get(0)), r8(row["calcs"].get(100)),
                        r8(row["calcs"].get(200)), r8(row["sL_exp"]),
                        r8(row["sL_exp"] + row["sT_exp"] * 100), r8(row["sL_exp"] + row["sT_exp"] * 200),
                        row["pure_source"]])

    total_entries = sum(len(v["entries"]) for v in plot_data["data"].values())
    total_systems = len(plot_data["data"])
    print(f"\nDone. {total_systems} systems, {total_entries} entries evaluated.")
    print(f"Outputs in {OUT_DIR}/")
    print(f"  all_calculations.csv")
    print(f"  best_database_per_system.csv")
    print(f"  sigma_T_comparison.csv")
    print(f"  plot_data.json")


if __name__ == "__main__":
    main()
