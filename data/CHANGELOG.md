# OpenLMPD changelog

Changes to the dataset, newest first.

# OpenLMPD v1.0 (2026-12-18)

First public release, together with the paper "From Open Data to Predictive Surface Tension of
Liquid Alloys: Benchmarking CALPHAD Descriptions with the Butler Equation" (N. Ellendt, Integrating
Materials and Manufacturing Innovation, submitted 2026/12/21).

| File | Version | Entries | Status |
|---|---|---|---|
| `surface_tension_v1_0.json` | 1.0 | 262 | complete release |
| `molar_volume_v1_0.json` | 1.0 | 56 | complete release (Iida and Guthrie 1988) |
| `density_v0_2.json` | 0.2 | 85 | demonstrator |
| `viscosity_v0_2.json` | 0.2 | 9 | demonstrator (Arrhenius correlations) |

Notes for users:
- 12 surface tension entries repeat a correlation that the same group had published before. They
  carry the field `duplicate_of` with the id of the original entry and should not be counted twice.
- `base_element` is the element with the highest atomic fraction. Entry ids are kept stable, so the
  first part of an id can differ from `base_element` for some alloys.
