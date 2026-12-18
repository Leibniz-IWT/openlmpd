# SPDX-License-Identifier: MIT
"""Central file locations of the repository.

All scripts in benchmark/ take their input and output paths from
here, so the repository can be moved anywhere without editing the scripts.
To run the benchmark on a newer OpenLMPD version, change OPENLMPD_JSON
(the file names of all versions are also listed in data/manifest.json).
"""
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Data
DATA_DIR = os.path.join(REPO, "data")
MANIFEST_JSON = os.path.join(DATA_DIR, "manifest.json")      # list of all property files
OPENLMPD_JSON = os.path.join(DATA_DIR, "surface_tension_v1_0.json")
MOLAR_VOLUME_JSON = os.path.join(DATA_DIR, "molar_volume_v1_0.json")
DENSITY_JSON = os.path.join(DATA_DIR, "density_v0_2.json")
VISCOSITY_JSON = os.path.join(DATA_DIR, "viscosity_v0_2.json")

# Thermodynamic databases
BINARY_TDB_DIR = os.path.join(REPO, "tdb", "binary")              # SGTE binary datasets
MULTI_TDB_DIR = os.path.join(REPO, "tdb", "multicomponent")       # COST507, MatCalc
LIQUID_TDB_DIR = os.path.join(REPO, "tdb", "openlmpd_liquid")      # OpenLMPD liquid set (released TDB)

# Outputs
RESULTS_DIR = os.path.join(REPO, "benchmark", "results")

os.makedirs(RESULTS_DIR, exist_ok=True)
