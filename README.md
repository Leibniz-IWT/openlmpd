<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./docs/logo/openlmpd_logo_white.svg">
    <img src="./docs/logo/openlmpd_logo.svg" alt="OpenLMPD – Open Liquid Metals Property Database" width="460">
  </picture>
</p>

<p align="center">
  Thermophysical properties of liquid metals and alloys, machine-readable,<br>
  and a digital workflow for the surface tension of liquid alloys in process modeling
</p>

<p align="center">
  <a href="https://openlmpd.uni-bremen.de"><img src="https://img.shields.io/badge/Web%20Interface-openlmpd.uni--bremen.de-0063AF?style=flat-square" alt="Web Interface"></a>
  <a href="./LICENSE"><img src="https://img.shields.io/badge/Code-MIT-green?style=flat-square" alt="Code license: MIT"></a>
  <a href="./data/LICENSE"><img src="https://img.shields.io/badge/Data-ODbL%201.0-lightgrey?style=flat-square" alt="Data license: Open Database License 1.0"></a>
  <!-- Replace XXXXXXX with the Zenodo concept DOI after the first release -->
  <a href="https://doi.org/10.5281/zenodo.XXXXXXX"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.XXXXXXX-blue?style=flat-square" alt="DOI"></a>
</p>

---

## About

OpenLMPD is a curated, machine-readable collection of thermophysical properties of liquid metals
and alloys. Its core is **surface tension**: 262 correlations sigma(T) = sigma_L + dsigma/dT (T - T_L)
from 64 publications, mainly from containerless methods (electromagnetic and electrostatic
levitation, free-falling droplets, microgravity), each with composition, method, atmosphere,
uncertainties where reported, full reference and curation record. **Liquid density, molar volume
and viscosity** are included as demonstrators of the same format.

The repository contains the complete digital workflow of the OpenLMPD paper:

1. **Surface tension data** (`data/`): the OpenLMPD dataset with JSON schema and documentation.
2. **Benchmark of the Butler equation** (`benchmark/`): the surface tension of all suitable alloys
   is calculated with every available CALPHAD description of the liquid (SGTE binary datasets,
   COST 507, MatCalc) and compared with the measurements.
3. **Thermodynamic database** (`tdb/openlmpd_liquid/`): the **OpenLMPD liquid set**, one selected
   liquid description for each of 37 binary pairs of 17 elements, as one TDB file.

With the data, the Butler solver in `openlmpd/` and the liquid set, the surface tension and the
surface composition of a liquid alloy can be calculated for process models (e.g. melt pool
simulations) and for the identification of process parameters.

## 🤝 A community project

OpenLMPD is a community project, and it grows with your contributions. We gladly include

- **further datasets from peer-reviewed articles**, in particular measurements of surface tension,
  density and viscosity of liquid metals and alloys. Raw data (temperature, value and uncertainty
  of the individual measurements) are especially welcome, since they allow an independent
  refitting and uncertainty analysis. Data from preprints or theses that are not peer reviewed are
  not included. A publication can be extracted into OpenLMPD entries with a large language model
  and the example prompt in [`data/EXTRACTION_PROMPT.md`](./data/EXTRACTION_PROMPT.md); every
  value has to be checked against the publication afterwards;
- **hints on errors in the database.** Every entry was checked against the original publication by
  a second person, and we have tried to avoid errors in values, compositions and references.
  Nevertheless, errors can occur. If you find one, please tell us; corrections are documented in
  [`data/CHANGELOG.md`](./data/CHANGELOG.md), and the id of an entry never changes.

Please open an [issue](https://github.com/Leibniz-IWT/openlmpd/issues) or write to
**openlmpd@uni-bremen.de**. Every contributor is named in the curation record of the entries.
New releases are archived on Zenodo with their own DOI, and the benchmark and the liquid set can be
recalculated with every release.

## 🌐 Web interface

Browse, filter and plot the database without installing anything:
**[openlmpd.uni-bremen.de](https://openlmpd.uni-bremen.de)**

## 📓 Examples

The notebooks can be viewed directly on GitHub (with all results and plots).

| Notebook | Content | Colab |
|---|---|---|
| [01_surface_tension](./examples/01_surface_tension.ipynb) | read sigma(T) of an alloy system, plot, value at a temperature | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Leibniz-IWT/openlmpd/blob/main/examples/01_surface_tension.ipynb) |
| [02_density](./examples/02_density.ipynb) | liquid density of elements and alloys | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Leibniz-IWT/openlmpd/blob/main/examples/02_density.ipynb) |
| [03_molar_volume](./examples/03_molar_volume.ipynb) | molar volume of the liquid elements | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Leibniz-IWT/openlmpd/blob/main/examples/03_molar_volume.ipynb) |
| [04_viscosity](./examples/04_viscosity.ipynb) | Arrhenius viscosity | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Leibniz-IWT/openlmpd/blob/main/examples/04_viscosity.ipynb) |
| [05_alloy_surface_tension_butler](./examples/05_alloy_surface_tension_butler.ipynb) | Butler equation: Al-Cu with COST 507, Ni-Cu-Fe with MatCalc mc_ni | local only (pycalphad 0.9.2) |

## 📂 Repository structure

```
data/                 OpenLMPD property files (one per property, listed in manifest.json)
  SCHEMA.md             description of every field;  schema.json  JSON Schema
  EXTRACTION_PROMPT.md  example prompt for the LLM-assisted extraction of a publication
  validate.py           checks property files against the schema
  CHANGELOG.md          all changes of the dataset
openlmpd/             Python package
  api.py                simple interface: find, table, value, load_tdb, alloy_surface_tension
  solver.py             Butler equation, any number of components
  analytical_mu.py      partial excess Gibbs energies of the liquid from a TDB (pycalphad)
  pure_reference.py     assignment of the pure-element surface tensions
  data_loader.py        reading of the property files
  surface_tension.py    Butler equation for binaries (numerical variant)
  paths.py              file locations used by the benchmark scripts
benchmark/            benchmark of the Butler equation and selection of the liquid set
  README.md             detailed documentation of all scripts, rules and outputs
  run_all.py            runs the complete pipeline
  results/              results of the published version
tdb/                  CALPHAD databases
  openlmpd_liquid/      OpenLMPD liquid set (openlmpd_liquid_v1.0.tdb)
  multicomponent/       COST 507, MatCalc mc_al, mc_fe, mc_ni
  binary/               708 SGTE binary datasets (all pairs that occur in OpenLMPD)
examples/             notebooks 01-05
docs/logo/            OpenLMPD logo
```

## 🚀 Getting started

```bash
git clone https://github.com/Leibniz-IWT/openlmpd.git
cd openlmpd
conda env create -f environment.yml   # Python 3.9, pycalphad 0.9.2
conda activate openlmpd
jupyter lab examples/
```

Notebooks 01-04 need only numpy, pandas and matplotlib and run with any recent Python.
The Butler calculation (notebook 05, `benchmark/`) needs pycalphad 0.9.2, which requires Python 3.9.

In Python:

```python
from openlmpd import api
api.table("Surface Tension", system="Cu-Ni", dT=(0, 100))          # values at T_L and T_L + 100 K
api.value("Ni_HastelloyX_Watanabe_2025", 1700, prop="Viscosity")     # mPa s
api.alloy_surface_tension({"Ni": 0.85, "Cu": 0.05, "Fe": 0.05, "Sn": 0.05}, 1750,
                          "openlmpd_liquid_v1.0")                     # OpenLMPD liquid set
```

Before using a calculated value, check that all binary pairs of the alloy are contained in the
database and that the liquid is homogeneous and stable (see
[`tdb/openlmpd_liquid/README.md`](./tdb/openlmpd_liquid/README.md)).

The data are plain JSON; the fields are described in [`data/SCHEMA.md`](./data/SCHEMA.md).
Curation rules in brief: values are entered as printed in peer-reviewed publications (no digitized
figures), every entry is checked against the publication by a second person (field `verified`),
all pure-element measurements are kept to show the spread between laboratories, and a correlation
that repeats one of an earlier publication is marked with `duplicate_of`.

## 🔬 Reproducing the paper

```bash
python benchmark/run_all.py
```

runs the complete benchmark (about 15 min) and writes all result tables and the liquid set. The
scripts, the rules of the benchmark and every output file are documented in
[`benchmark/README.md`](./benchmark/README.md). The figures are part of the open-access paper
and are not kept in this repository; all numbers shown in them are contained in
`benchmark/results/`.

## 📄 Versions

| Part | Version |
|---|---|
| Surface tension (`surface_tension_v1_0.json`) | 1.0 |
| Molar volume (`molar_volume_v1_0.json`) | 1.0 |
| Density (`density_v0_2.json`) | 0.2, demonstrator |
| Viscosity (`viscosity_v0_2.json`) | 0.2, demonstrator |
| OpenLMPD liquid set (`openlmpd_liquid_v1.0.tdb`) | 1.0 |

Each property file has its own version, which changes only when its values change; the release of
the whole database is given in `data/manifest.json`, all changes in
[`data/CHANGELOG.md`](./data/CHANGELOG.md). The OpenLMPD paper is based on surface tension v1.0.

## 🧪 Thermodynamic databases

| Database | Source | License |
|---|---|---|
| OpenLMPD liquid set | this repository, `tdb/openlmpd_liquid/` | [ODbL 1.0](http://opendatacommons.org/licenses/odbl/1.0/), contents [DbCL 1.0](http://opendatacommons.org/licenses/dbcl/1.0/) |
| SGTE collection of binary datasets (708 of 2773 datasets) | B. Hallstedt, Calphad 89 (2025) 102833, see [`tdb/binary/NOTICE.md`](./tdb/binary/NOTICE.md) | CC BY 4.0 |
| COST 507 | Ansara, Dinsdale, Rand (eds.), 1998 | see [`tdb/multicomponent/NOTICE.md`](./tdb/multicomponent/NOTICE.md) |
| MatCalc open databases mc_al, mc_fe, mc_ni | [matcalc.at](https://www.matcalc.at/index.php/databases/open-databases), TU Wien | [ODbL 1.0](http://opendatacommons.org/licenses/odbl/1.0/), contents [DbCL 1.0](http://opendatacommons.org/licenses/dbcl/1.0/); modified for pycalphad |

Please cite the original assessments when you use a binary dataset or the liquid set; the
references are in the file headers, at the end of `openlmpd_liquid_v1.0.tdb` and in
`tdb/binary/binary_assessments_evaluated.csv`.

## 📜 Licenses

| Content | License |
|---|---|
| Code (all Python files, scripts and notebooks) | [MIT](./LICENSE) |
| OpenLMPD databases (`data/*.json`) and OpenLMPD liquid set (`tdb/openlmpd_liquid/`) | [Open Database License (ODbL) 1.0](http://opendatacommons.org/licenses/odbl/1.0/); individual contents: [Database Contents License (DbCL) 1.0](http://opendatacommons.org/licenses/dbcl/1.0/); see [`data/LICENSE`](./data/LICENSE) |
| SGTE binary datasets (`tdb/binary/`) | CC BY 4.0, see [`NOTICE.md`](./tdb/binary/NOTICE.md) |
| MatCalc databases (`tdb/multicomponent/mc_*`), including the versions modified for pycalphad | [ODbL 1.0](http://opendatacommons.org/licenses/odbl/1.0/); individual contents: [DbCL 1.0](http://opendatacommons.org/licenses/dbcl/1.0/); see [`NOTICE.md`](./tdb/multicomponent/NOTICE.md) |
| Logo (`docs/logo/`) | OpenLMPD logo, © University of Bremen; may be used to refer to OpenLMPD |

## 📖 How to cite

If you use OpenLMPD, the liquid set or the code, please cite the paper, the archived version on
Zenodo and the original publications of the data and of the thermodynamic assessments:

> N. Ellendt, *From Open Data to Predictive Surface Tension of Liquid Alloys: Benchmarking
> CALPHAD Descriptions with the Butler Equation*, Integrating Materials and Manufacturing
> Innovation, submitted (2026/12/21).
>
> C. Souza Santiago, M. Al-Osman, N. Ellendt, *OpenLMPD: Open Liquid Metals Property Database*,
> version 1.0, Zenodo (2026),
> https://doi.org/10.5281/zenodo.XXXXXXX.

Citation metadata is in [`CITATION.cff`](./CITATION.cff); GitHub shows it under **"Cite this repository"**.

## 🙏 Acknowledgements

OpenLMPD is the work of many people. Thank you to everyone who supported the project.

**Data curation and validation**
- Carolina Souza Santiago (University of Bremen): data extraction and verification
- Mariam Al-Osman (University of Bremen): data extraction and verification

**Thermodynamic databases**
- Bengt Hallstedt and SGTE, for compiling and openly publishing the SGTE collection of binary datasets
  (B. Hallstedt, Calphad 89 (2025) 102833, https://doi.org/10.1016/j.calphad.2025.102833)
- The MatCalc team at TU Wien, for the open MatCalc databases mc_al, mc_fe and mc_ni
- The authors of the COST 507 light alloy database (Ansara, Dinsdale, Rand, 1998)

**Software**
- [pycalphad](https://pycalphad.org) (R. Otis, Z.-K. Liu), used to read the CALPHAD databases

**Measurements**
- All authors of the publications compiled in OpenLMPD; every entry cites its source.

## ✉️ Contact

**OpenLMPD**, Particles and Process Engineering, University of Bremen<br>
openlmpd@uni-bremen.de<br>
Curator: Dr.-Ing. Nils Ellendt
