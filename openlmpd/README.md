# `openlmpd` – Python package

`api.py` is the simple interface for reading OpenLMPD and for the Butler calculation; the examples
in `examples/` use only this module. The other modules are the calculation code used for the
OpenLMPD paper, unchanged. Run your
scripts from the repository root, or add the repository root to `sys.path`.

| Module | Purpose | Main functions |
|---|---|---|
| `api.py` | Simple interface. Reading needs only numpy/pandas; the Butler part uses `solver.py`, `analytical_mu.py`, `pure_reference.py` and `data_loader.py`. | `find`, `table`, `entry`, `value`, `label`, `alloy_surface_tension`, `pure_element_data`, `load_tdb` |
| `data_loader.py` | Reads OpenLMPD JSON files. | `load_molar_volume(path)`, `load_surface_tension_data(path)`, `sigma_pure_at_T`, `molar_volume_at_T` |
| `pure_reference.py` | Rule that selects the pure-element surface tension used for an alloy entry: same study → same research group → reference group (DLR Cologne) → median of all OpenLMPD entries. Research groups are assigned by author names in `GROUP_RULES`. | `PureReference(db).for_entry(entry, elements)`, `is_usable(entry)` |
| `analytical_mu.py` | Excess Gibbs energy of the liquid from a TDB file (pycalphad), symbolic partial derivatives (sympy), compiled to fast numerical functions. | `build_mu_functions(db, elements)` |
| `solver.py` | Butler equation for any number of components, using `analytical_mu`. Used for all multicomponent results and for the ideal-solution reference. | `solve_butler(x_bulk, T, db, elements, sigma_params, vol_params)` |
| `surface_tension.py` | Butler equation for binaries with numerical Gibbs energies (`pycalphad.calculate` + splines). Used for the binary screening (benchmark step 2). | `solve_butler_binary(...)` |

## Model

Butler equation for component *i* of an *n*-component liquid:

σ = σᵢ + (RT/Aᵢ) ln(xᵢˢ/xᵢᵇ) + (1/Aᵢ) [Gᵢᴱ'ˢ(T, xˢ) − Gᵢᴱ'ᵇ(T, xᵇ)],  i = 1 … n

- σᵢ(T): pure-element surface tension from OpenLMPD (`pure_reference.py`)
- Aᵢ = 1.091 · N_A^(1/3) · Vᵢ^(2/3): molar surface area from the molar volume (`data/molar_volume_v1_0.json`)
- Gᵢᴱ'ᵇ: partial excess Gibbs energy of *i* in the bulk liquid, from the TDB file
- Gᵢᴱ'ˢ = β · Gᵢᴱ'ᵇ(T, xˢ) with β = 0.83: surface excess energy
- xˢ: surface composition, solved such that all *n* equations give the same σ

## Example with `api.py`

```python
from openlmpd import api
entry = api.entry("Cu_Al40Cu60_Brillo_2010", "Surface Tension")
sigma, x_surf = api.alloy_surface_tension(api.composition_of(entry), 1300, "COST507", pure=entry)
```

## Example with the modules directly

```python
import json
from openlmpd import api
from openlmpd.data_loader import load_molar_volume
from openlmpd.pure_reference import PureReference
from openlmpd.solver import solve_butler

st = api.load("Surface Tension")                                   # all surface tension entries
mv = load_molar_volume("data/molar_volume_v1_0.json")
pure = PureReference(st)
tdb = api.load_tdb("COST507")

entry = st["Al_Al90Cu10_Schmitz_2014"]
els = [c["element"] for c in entry["composition"]["components"]]
x = [c["at"] / 100 for c in entry["composition"]["components"]]
sigma_pure, level = pure.for_entry(entry, els)      # pure-element data and selection level
T = entry["parameters"]["T_L"]["value"]

sigma, x_surf = solve_butler(x, T, tdb, els, sigma_pure, mv)
print(f"sigma = {sigma:.3f} N/m at {T} K (pure elements: {level})")
print(f"measured: {entry['parameters']['sigma_L']['value']} N/m")
```

## Requirements

Python 3.9, **pycalphad 0.9.2**, numpy < 2, sympy, scipy. Newer pycalphad versions (≥ 0.11) changed
the symbolic model interface used in `analytical_mu.py`; the code has not been ported to them.
