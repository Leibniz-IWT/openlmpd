# OpenLMPD data format

The machine-readable form of this description is the JSON Schema [`schema.json`](./schema.json)
(draft 2020-12). Check a file against it, plus consistency rules the schema cannot express
(id = key, alloy system = components, base element = main element, compositions sum to 100 %,
DOI and title identical in the `doi`/`title` fields and the RIS record):

```bash
pip install jsonschema
python data/validate.py                       # all files listed in data/manifest.json
python data/validate.py my_new_entries.json   # any file in OpenLMPD format
```

New entries can be extracted from a publication with a large language model and the example
prompt in [`EXTRACTION_PROMPT.md`](./EXTRACTION_PROMPT.md) (supplementary Box S-1 of the OpenLMPD
paper). Every value has to be checked against the publication afterwards; `T_min` and `T_max` are
often not stated as numbers and are then taken manually from the figures.

OpenLMPD consists of one file per property. The file `manifest.json` lists them, and programs
(the web interface, `validate.py`) load the files listed there:

| Property | File | Entries (OpenLMPD v1.0) |
|---|---|---|
| Surface tension | `surface_tension_v1_0.json` | 262 |
| Molar volume | `molar_volume_v1_0.json` | 56 |
| Density | `density_v0_2.json` | 85 |
| Viscosity | `viscosity_v0_2.json` | 9 |

All property files have the same entry structure; they differ only in `property`, `unit`, the
correlation parameters and the measured quantity in `raw_data`. This document first describes the
surface tension file in full and then the differences for the other properties. All files are plain
JSON and can be read with any JSON library:

```python
import json
db = json.load(open("data/surface_tension_v1_0.json", encoding="utf-8"))
entry = db["Cu_Pure_Copper_Amore_2011"]
print(entry["parameters"]["sigma_L"]["value"])   # 1.33 (N/m)
```

## File structure

The file is one JSON object. Each key is the unique `id` of an entry; each value is one entry.
One entry describes **one measurement series of one composition from one publication**, given as a
correlation of surface tension against temperature.

Surface tension v1.0: 262 entries, 27 elements, 71 pure-element entries, 143 binary, 37 ternary and
11 entries with four or more components.

### Overview of one entry

```text
<id>                          key of the entry, e.g. "Cu_Pure_Copper_Amore_2011"
├── id, base_element, alloy_system
├── composition
│   ├── label
│   └── components[]          element, at, wt
├── property, unit, phase
├── correlation_type          form of the correlation, e.g. linear in T - T_L
├── parameters                sigma_L, sigma_T, T_L, T_min, T_max (each with value and unit)
├── duplicate_of              id of the earlier publication of the same correlation, or null
├── raw_data                  available, source, T[], sigma[], sigma_std[]
├── method                    technique, atmosphere
├── reference                 authors, title, journal, year, doi, ris
├── curator[]                 name, affiliation, email, orcid, role, corresponding, date_added
├── verified                  true after the check against the publication
├── data_type                 "experimental"
└── notes
```

The other property files use the same structure with their own `parameters` and `raw_data`
fields (see [Other properties](#other-properties)).

## Fields of a surface tension entry

### Identification

| Field | Type | Description |
|---|---|---|
| `id` | string | Unique identifier, `<element>_<composition>_<first author>_<year>`, e.g. `Al_Al90Cu10_Schmitz_2014`. Ids are never changed once published, so that results and citations stay valid (see CHANGELOG, v0.11). |
| `base_element` | string | Element with the highest atomic fraction. For 50:50 binaries the stored element is kept. |
| `alloy_system` | string | Elements of the alloy joined by `-`, sorted by atomic content (highest first; equal contents: base element first, then alphabetical), e.g. `Al-Cu` for Al90Cu10 and `Cu-Al` for Cu83Al17; the element symbol for pure elements. The order therefore depends on the composition: to find all alloys of one system, compare the set of elements, not the string. |

### Composition

| Field | Type | Description |
|---|---|---|
| `composition.label` | string | Composition as written by the authors. |
| `composition.components[]` | array | One object per element. |
| `components[].element` | string | Element symbol. |
| `components[].at` | number or null | Content in at.%. |
| `components[].wt` | number or null | Content in wt.%. |

Both at.% and wt.% are stored; the value not given in the paper was converted. `null` is used only
where a composition is not defined by amounts (the Cu–S Szyszkowski entry, where the S content is a
variable of the correlation).

### Property and correlation

| Field | Type | Description |
|---|---|---|
| `property` | string | `"Surface Tension"` |
| `unit` | string | `"N/m"` |
| `phase` | string | `"Liquid"` |
| `correlation_type` | string | Form of the correlation. 261 entries: `linear: sigma(T) = sigma_L + sigma_T * (T - T_L)`. One entry: Szyszkowski isotherm (Cu–S). |
| `parameters.sigma_L` | object | Surface tension at the reference temperature `T_L` (`value`, `unit` = N/m, optional `uncertainty`). |
| `parameters.sigma_T` | object | Temperature coefficient dσ/dT (`value`, `unit` = N/(m·K), optional `uncertainty`). |
| `parameters.T_L` | object | Reference temperature of the correlation, in K. Usually the liquidus or melting temperature; other reference temperatures used by the authors (e.g. a eutectic temperature) are kept. |
| `parameters.T_min`, `parameters.T_max` | object | Temperature range of the measurement in K; `null` if not reported. |
| `parameters.Gamma_sat`, `lnk_A`, `lnk_B`, `dH_ad`, `dS_ad` | object | Only for the Szyszkowski entry: saturation adsorption and adsorption constants. |

Every parameter is an object `{"value": ..., "unit": ...}`, optionally with `"uncertainty"`
(same unit as the value). The uncertainty is stored only if the paper states it numerically for the
correlation parameter (surface tension v1.0: 16 entries for `sigma_L`, 12 for `sigma_T`). It is not estimated by the
curators.

### Raw data

| Field | Type | Description |
|---|---|---|
| `raw_data.available` | boolean | `true` if individual measurement points are stored. |
| `raw_data.source` | string or null | Where the raw data come from, e.g. `"paper-supplementary"`. |
| `raw_data.T`, `raw_data.sigma`, `raw_data.sigma_std` | object | Vectors of temperature (K), surface tension (N/m) and its standard deviation (N/m). |

Raw data are only entered when the authors give them as numbers (tables, supplementary files).
**Values are never digitised from figures.**

### Measurement method

| Field | Type | Description |
|---|---|---|
| `method.technique` | string | Levitation or measurement technique, e.g. `EML, Oscillating Drop`, `EML, Oscillating Drop (Microgravity)`, `ESL, Oscillating Drop`, `Aerodynamic Levitation, Oscillating Drop`, `Free-Fall Oscillating Droplet`, `Sessile Drop`. |
| `method.atmosphere` | string | Atmosphere as described by the authors (gas, gas mixture, vacuum, oxygen partial pressure if given). Free text. |
| `data_type` | string | `"experimental"` (measured values from one publication) or `"compilation"` (recommended values from a data compilation, e.g. Iida and Guthrie 1988). All surface tension entries are experimental. |
| `notes` | string | Present in every entry; empty string if there is nothing to note. All further experimental information given in the paper: sample mass and size, purity and supplier, set-up, vacuum level, temperature measurement, evaluation details, uncertainty statements, deviations from the standard correlation form. In the current release all `notes` of all property files are empty. |

### Reference

| Field | Type | Description |
|---|---|---|
| `reference.authors` | string | Author list as printed. |
| `reference.title` | string | Title of the publication. |
| `reference.journal` | string | Journal or publisher. |
| `reference.year` | integer | Year of publication. |
| `reference.doi` | string or null | DOI of the publication. |
| `reference.ris` | string | Complete reference in RIS format, for import into reference managers. |
| `duplicate_of` | string or null, optional | Id of the entry with the original publication of the correlation, if this entry repeats a correlation published before by the same group (e.g. the same measurement in a later overview paper). The entry is kept for completeness, but must not be counted twice; `openlmpd/pure_reference.py` excludes it from statistics and from the benchmark. 12 entries in surface tension v1.0. |

### Curation

| Field | Type | Description |
|---|---|---|
| `curator[]` | array | Everyone who contributed to the entry. |
| `curator[].name`, `affiliation`, `orcid`, `email` | string or null | Identification of the person. |
| `curator[].role` | string | `data extraction`, `data verification`, `database curation`. AI-assisted extraction is stated in the role. |
| `curator[].corresponding` | boolean | Contact person for the entry. |
| `curator[].date_added` | string | Date (ISO 8601) the contribution was added. |
| `verified` | boolean | `true` once a second person has checked every value of the entry against the publication. New entries start with `false`. |

## Curation rules

1. The database focuses on containerless methods (levitation, free fall, microgravity). The
   technique of every entry is recorded in `method.technique`, so entries can be filtered by method
   (surface tension v1.0 also contains 7 sessile drop entries).
2. Values are entered as printed in the paper. No digitising of figures.
3. Preprints are not entered; only peer-reviewed publications.
4. Every pure-element entry is kept, even if several studies report the same element, because the
   spread between laboratories is itself information.
5. Each entry is extracted by one person and checked by a second person, which sets `verified` to
   `true` (surface tension v1.0: 239 of 262 entries verified; the remaining 23, the additions of 2025/2026, are being checked).
6. Corrections never change the `id`; they are listed in `CHANGELOG.md`.

## Manifest (`manifest.json`)

| Field | Description |
|---|---|
| `name`, `title`, `version`, `date` | Release of the whole database (v0.12 on). |
| `license`, `license_url`, `contents_license`, `contents_license_url` | Open Database License (ODbL) 1.0 for the databases, Database Contents License (DbCL) 1.0 for their individual contents (see `LICENSE`). |
| `files[]` | One object per property file: `property` (value of the `property` field of every entry in the file), `file` (path relative to the manifest), `version` of the file, number of `entries`, `description`. |

A property file keeps its own version number; it is increased only when its content changes.
`validate.py` checks that every entry of a file has the property given in the manifest and that the
number of entries agrees.

## Other properties

The fields are the same as for surface tension. Differences:

| Property | `unit` | `correlation_type` | Parameters | `raw_data` vectors |
|---|---|---|---|---|
| `"Density"` | `kg/m^3` | `linear: rho(T) = rho_L + rho_T * (T - T_L)` | `rho_L` (kg/m³), `rho_T` (kg/(m³·K)), `T_L`, `T_min`, `T_max` | `rho`, `rho_std` |
| `"Molar Volume"` | `cm^3/mol` | `linear: V(T) = V_L * (1 + alpha_m * (T - T_L))` | `V_L` (cm³/mol), `alpha_m` (volume expansion coefficient, 1/K), `T_L`, `T_min`, `T_max` | `V`, `V_std` |
| `"Viscosity"` | `mPa·s` | `arrhenius: eta(T) = eta_0 * exp(E_A / (R * T))` | `eta_0` (mPa·s), `E_A` (J/mol), `T_L`, `T_min`, `T_max` | `eta`, `eta_std` |

The density and molar volume files contain the values of 56 elements at the melting point from
the compilation of Iida and Guthrie (1988) (`data_type` = `"compilation"`). Since v0.13 the density
file also contains measurements on alloys, and the viscosity file the first Arrhenius correlations.
The same `id` may occur in several property files (e.g. the density and the surface tension of one
publication and composition); ids are unique within each file. Before v0.12, both were
stored together in `molarvolume.json` (`property` = `"Density and Molar Volume"`, `rho_L` in g/cm³,
`Lambda` = −dρ/dT in 10⁻⁴ g/(cm³·K), `alpha_m` in 10⁻⁴ 1/K); v0.12 split this file and converted the
units, the values are unchanged. The molar volume is used for the molar surface areas in the Butler
equation (`openlmpd/data_loader.py`, `load_molar_volume`).
