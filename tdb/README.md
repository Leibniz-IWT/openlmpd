# Thermodynamic databases

The Butler calculation needs the excess Gibbs energy of the liquid phase. It is taken from CALPHAD
databases in TDB format, read with [pycalphad](https://pycalphad.org) 0.9.2.

| Folder | Content | Files | License |
|---|---|---|---|
| `openlmpd_liquid/` | **OpenLMPD liquid set**: one selected liquid description for each of 37 binary pairs (17 elements), result of the benchmark of the OpenLMPD paper | `openlmpd_liquid_v1.0.tdb` | [ODbL 1.0](http://opendatacommons.org/licenses/odbl/1.0/), contents [DbCL 1.0](http://opendatacommons.org/licenses/dbcl/1.0/); see `openlmpd_liquid/README.md` |
| `multicomponent/` | COST 507 light metal database; MatCalc open databases mc_al, mc_fe, mc_ni | 4 `.tdb` files | see `multicomponent/NOTICE.md` (MatCalc: ODbL 1.0, contents DbCL 1.0) |
| `binary/` | 708 datasets from the SGTE collection of binary datasets (Hallstedt 2025): all datasets of the pairs that occur in OpenLMPD, as needed to repeat the benchmark | 708 `.tdb` files | CC BY 4.0, see `binary/NOTICE.md` |

`openlmpd.api.load_tdb(name)` loads a database by its file name without `.tdb`, e.g.
`openlmpd_liquid_v1.0`, `COST507`, `mc_ni_v2036` or `AlCu-04Wit`, or any `.tdb` file by its path.

For an alloy with more than two elements the database must describe the liquid of all element
pairs. COST 507 and the MatCalc databases also contain ternary parameters for some systems; the
OpenLMPD liquid set contains binary parameters only. Only the LIQUID phase is used. Datasets with
associate species in the liquid (liquid species other than the elements) cannot be used with the
element-based Butler equation; 11 such datasets are listed in
`benchmark/results/excluded_associate_liquids.csv`.

`binary/binary_assessments_evaluated.csv` lists the datasets that differ in their excess Gibbs
energy and were evaluated in the paper, with reference and DOI. The complete SGTE collection
(2773 datasets) is available as supplementary data of Hallstedt (2025), see `binary/NOTICE.md`.
