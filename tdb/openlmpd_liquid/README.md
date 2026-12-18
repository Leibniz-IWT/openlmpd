# OpenLMPD liquid set

`openlmpd_liquid_v1.0.tdb` contains one selected CALPHAD description of the liquid phase for each
of 37 binary pairs of 17 elements (Ag, Al, Au, Co, Cu, Fe, Mo, Nb, Ni, Pt, Si, Sn, Ta, Ti, V, W, Zr).
Every description was selected against measured surface tensions of binary, ternary or
multicomponent alloys in OpenLMPD (benchmark of the OpenLMPD paper, see `benchmark/README.md`).
The file is meant for surface tension calculations with the Butler equation.

| | |
|---|---|
| Version | 1.0 (2026-12-06) |
| Phases | LIQUID only |
| Parameters | 118 (17 pure liquids, 101 binary interaction parameters) |
| Ternary parameters | none (Muggianu extrapolation of the binary pairs) |
| Format | TDB, as the MatCalc open databases; read with pycalphad 0.9.2 and 0.12 without warnings |
| License | [ODbL 1.0](http://opendatacommons.org/licenses/odbl/1.0/), individual contents [DbCL 1.0](http://opendatacommons.org/licenses/dbcl/1.0/) |

## Use

```python
from openlmpd import api

# surface tension (N/m) and surface composition of Ni85Cu5Fe5Sn5 at 1750 K
sigma, x_surface = api.alloy_surface_tension({"Ni": 0.85, "Cu": 0.05, "Fe": 0.05, "Sn": 0.05},
                                             1750, "openlmpd_liquid_v1.0")
```

Before a result is used, check that

1. **every binary pair of the alloy is contained in the file.** A missing pair is *not* ideal by
   intention. If a pair of a segregating element is missing, the calculation silently uses ideal
   mixing for it, which caused errors of 25 to 31 % in the paper;
2. **the bulk liquid is homogeneous and stable** at this composition and temperature. The Butler
   solver also returns a surface tension for an unstable liquid. Cu-Fe-Mo (liquid miscibility gap)
   is not covered; use MatCalc mc_fe for this system;
3. **the temperature lies within the range of the pure-element data**, since the linear
   pure-element correlations are often extrapolated far from the melting point.

Within these limits, the paper reports a mean absolute percentage error of 4.1 % for binary,
4.9 % for ternary (without Cu-Fe-Mo) and 1.3 to 4.6 % for two multicomponent alloys. The
temperature coefficient dsigma/dT is reproduced in sign, but not quantitatively.

The file is **not suitable for phase diagram calculations**: it has no solid phases, and the pairs
come from different, mutually not optimized assessments.

## Content of the file

- **Header:** version, purpose, license, notes on the use and a table of all pairs with reference
  code and the data on which the description was selected.
- **Parameters:** taken unchanged from the sources; every parameter has a reference code
  (`REF:<source>`; `REF:SGTE-unary` for the pure liquids). Missing upper temperature limits of the
  sources were set to 6000 K. Element reference data (SER): Dinsdale, Calphad 15 (1991) 317-425.
- **List of references** at the end of the file: original assessment of every pair; for datasets
  of the SGTE collection also B. Hallstedt, Calphad 89 (2025) 102833.

Sources: 28 SGTE binary datasets, COST 507 (Al-Si, Fe-Si, Nb-Ti, Ta-Ti) and MatCalc mc_ni v2.036
(Co-Ni, Cu-Nb, Nb-Zr, Ni-W, Ni-Zr). Since parameters of the MatCalc databases (ODbL 1.0) are
included, the file is published under the ODbL 1.0. Please cite the OpenLMPD paper and the
original assessments listed in the file.

## How the file is made

```bash
python benchmark/run_all.py      # steps 9, 9b and 10 write and check the file
```

`benchmark/build_selected_tdb.py` copies the parameters of the selected descriptions,
`benchmark/finalize_selected_tdb.py` adds header, reference codes and reference list, and
`benchmark/verify_selected_tdb.py` checks that the excess Gibbs energy of every pair equals its
source (deviation 0 J/mol) and that all ternary and higher alloys are reproduced (4.95e-7 N/m).

Errors or questions: please open an issue or write to openlmpd@uni-bremen.de.
