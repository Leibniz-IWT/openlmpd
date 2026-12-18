# Butler benchmark and OpenLMPD liquid set

The scripts in this folder are the complete pipeline of the OpenLMPD paper (step 2 and step 3 of
the workflow). They calculate the surface tension of every suitable alloy in OpenLMPD with the
Butler equation and every available CALPHAD description of the liquid, compare the results with
the measurements, select one description per binary pair (the OpenLMPD liquid set) and write the
set as one TDB file. All numbers, tables and data files behind Figs. 6 to 9 and Tables 1 to 5 of
the paper are produced here.

Contents

1. Requirements
2. Running the pipeline
3. Rules of the benchmark
4. The scripts, step by step
5. Scripts for the numbers of the paper (`paper_numbers/`)
6. Output files
7. Using a newer OpenLMPD release or other databases
8. Known limitations
9. History

---

## 1. Requirements

- Python 3.9 and **pycalphad 0.9.2**. Newer pycalphad versions changed the symbolic model interface
  that `openlmpd/analytical_mu.py` uses; with them the analytical chemical potentials fail.
- numpy < 2, sympy, scipy, pandas, matplotlib (see `requirements.txt` or `environment.yml`).

```bash
conda env create -f environment.yml      # creates the environment "openlmpd"
conda activate openlmpd
```

Input files (all in this repository):

| Input | Path | Content |
|---|---|---|
| Surface tension data | `data/surface_tension_v1_0.json` | 262 entries; entries with `duplicate_of` are not used |
| Molar volumes | `data/molar_volume_v1_0.json` | molar volume and expansion of the liquid elements (Iida and Guthrie 1988) |
| SGTE binary datasets | `tdb/binary/` | the 708 datasets of the SGTE collection (Hallstedt 2025) for all pairs that occur in the data |
| Multicomponent databases | `tdb/multicomponent/` | COST 507, MatCalc mc_al, mc_fe, mc_ni (versions readable by pycalphad) |
| Reference list | `benchmark/tdb_references.bib` | bibliography of the paper, used for the reference list of the TDB file |

All paths are defined in `openlmpd/paths.py`; the scripts contain no absolute paths.

## 2. Running the pipeline

From the repository root:

```bash
python benchmark/run_all.py             # steps 1 to 11
```

Run time: about 15 min on a standard PC with two cores; most of it is step 4 (all combinations of
the ternary systems, about 8 min).

Single steps can be run as `python benchmark/<script>.py`, but only in the order of Section 4,
because every step reads the outputs of the previous ones. The scripts in `paper_numbers/` are run
from the folder `benchmark/`. All outputs are written to `benchmark/results/`; the results of the
published version are included, so that the numbers of the paper can be checked without
running the pipeline. A complete run reproduces them exactly.

## 3. Rules of the benchmark

**Data.** All surface tension entries with a linear correlation sigma(T) = sigma_L + dsigma/dT
(T - T_L) and a numeric composition are used (`openlmpd/pure_reference.py: is_usable`). Entries
that repeat a correlation of an earlier publication of the same group (field `duplicate_of`) are
not used, so that no correlation counts twice. Every correlation is evaluated at T_L, T_L + 100 K
and T_L + 200 K and compared with the measured correlation at the same temperatures.

**Pure elements.** The surface tension of the pure elements is assigned per alloy entry and
element in this order (`openlmpd/pure_reference.py`): (i) the same publication, (ii) the same
research group (median of its publications), (iii) the reference group of Egry and Brillo at DLR
Cologne, (iv) the median of all OpenLMPD entries. The level used is reported with every result
(column `pure_source`: `same study`, `same group`, `reference group`, `fallback`). The assignment
of studies to research groups is listed in `pure_reference_groups.md`. Molar volumes and thermal
expansion: Iida and Guthrie (1988).

**Liquid descriptions.** For every binary pair the candidates are all SGTE binary datasets of the
pair, COST 507, the MatCalc databases mc_al, mc_fe, mc_ni and the ideal solution (`IDEAL`).
Candidates whose excess Gibbs energy of the liquid agrees within 1 J/mol on a grid of 10
compositions (x = 0.05 to 0.95) and 6 temperatures (800 to 3000 K) are one description, since
the Butler equation uses only this quantity. A multicomponent database without parameters for a
pair belongs to the group of the ideal solution. Datasets with associate species in the liquid
(liquid species other than the elements) are excluded, since the element-based implementation
would treat their liquid as ideal.

**Model.** Butler equation with beta = 0.83 and L = 1.091 (molar surface area); partial excess
Gibbs energies analytically from pycalphad (`openlmpd/analytical_mu.py`); surface composition by
a softmax parametrization and Levenberg-Marquardt minimization (`openlmpd/solver.py`). For more
than two components the excess Gibbs energy is the sum of the binary Redlich-Kister terms
(Muggianu extrapolation, no ternary parameters), unless a complete multicomponent database is
evaluated as a whole (step 8).

**Error measures.** Root-mean-square error (RMSE) in N/m and mean absolute percentage error (MAPE).

**Selection of the liquid set** (step 5, three stages):

1. *Binary stage.* For each binary system with data, the assessed description with the lowest
   RMSE against the binary data is selected. The ideal solution is calculated for comparison, but
   never selected.
2. *Ternary stage.* Pairs selected in the binary stage stay fixed. For pairs without binary data,
   every assessed description is combined, and the combination with the lowest RMSE against the
   ternary data is taken. Exception: Cu-Fe-Mo (liquid miscibility gap) is not used for the set;
   for this system the complete MatCalc mc_fe database is used (`EXCEPTIONS` in
   `select_bestof.py`). This is a decision for this system, not a general fallback.
3. *Multicomponent stage.* For Ni85Cu5Fe5Sn5 and Vit106a, all pairs already in the set stay fixed,
   and every combination of assessed descriptions of the remaining pairs is evaluated (21 and 672
   combinations).

Pairs that occur in no data set are not part of the liquid set. There is no fallback rule.

## 4. The scripts, step by step

`run_all.py` runs the steps in this order.

### Step 1: `unique_liquid.py` - different liquid descriptions per pair

Finds all candidate databases of every binary pair that occurs in the data (SGTE datasets by
their file name prefix, e.g. `AlCu-15Lia.tdb`, plus the multicomponent databases), evaluates the
excess Gibbs energy of the liquid on the grid described above and groups identical descriptions.
Datasets with associate liquid species are excluded and listed.

- Reads: OpenLMPD, `tdb/binary/`, `tdb/multicomponent/`
- Writes: `unique_liquid.json`, `unique_liquid_summary.csv`, `excluded_associate_liquids.csv`

### Step 2: `evaluate_all.py` - binary alloys with every candidate

Calculates the surface tension of every binary entry with every candidate database at T_L,
T_L + 100 K and T_L + 200 K (numerical solver `openlmpd/surface_tension.py`, which agrees with the
analytical solver to 1e-5 N/m) and selects the best database per binary system.

- Reads: OpenLMPD, molar volumes, `tdb/`
- Writes: `all_calculations.csv`, `best_database_per_system.csv`, `sigma_T_comparison.csv`, `plot_data.json`

### Step 3: `add_ideal_binary.py` - ideal solution as additional candidate

Adds the ideal solution for every binary entry and selects the best *assessed* description per
system again (the ideal solution is kept for comparison, but not selected).

- Reads and updates: `all_calculations.csv`, `best_database_per_system.csv`, `sigma_T_comparison.csv`

### Step 4: `all_combinations.py` - ternary alloys, all combinations

For every ternary system with data, every combination of the different descriptions of the three
pairs is evaluated with the analytical solver (`openlmpd/solver.py`). The function `pair_xs`
returns the binary excess Gibbs energy of one description without the normalization by the
binary site fractions that pycalphad applies in a binary model, so that the sum over the pairs is
the Muggianu extrapolation. The module also provides `load_db` and the combination of pair terms
used by steps 5, 7 and 8.

- Reads: step 1, OpenLMPD, `tdb/`
- Writes: `results_allcombos.csv`, `allcombos_summary.csv`

### Step 5: `select_bestof.py` - OpenLMPD liquid set

Applies the three selection stages of Section 3 and evaluates all ternary and higher alloys with
the selected set (Cu-Fe-Mo with mc_fe).

- Reads: steps 1 to 4
- Writes: `best_liquid_per_pair.csv` (the liquid set: pair, selected description, identical
  databases, basis of the selection, RMSE on that basis), `bestof_multi_combinations.csv`,
  `results_bestset.csv`

### Step 6: `build_evaluation_results.py` - main result table

Combines the binary alloys (selected description per system) and the ternary and higher alloys
(liquid set) into one table; this is the basis of the parity plot and the accuracy table.

- Writes: `evaluation_results.csv` (513 rows)

### Step 7: `robustness_checks.py` - strategies and pure-element rule

(1) Leave-one-out test of the selection per binary system (not used in the paper);
(2) one source for all systems (ideal solution, COST 507, mc_al, mc_fe, mc_ni) compared with the
selected, the median and the worst description on the same points (Table 2 of the paper);
(3) the pure-element rule compared with the median of all sources and with the reference group
for every element (supplementary Table S-II).

- Writes: `robustness_summary.json`

### Step 8: `evaluate_ternary_db.py` - multicomponent databases with ternary parameters

Evaluates the ternary alloys with COST 507 and the MatCalc databases as complete databases,
including their ternary interaction parameters, with the same solver and pure-element rule.

- Writes: `results_ternarydb.csv`

### Step 9: `build_selected_tdb.py` - TDB file of the liquid set

Writes the liquid set as one TDB file, LIQUID phase only. For every pair all binary LIQUID
parameters are copied from exactly one source; the Gibbs energies of the pure liquids (SGTE unary
data) are copied from the first source that contains the element. Functions whose names collide
between sources with different expressions are renamed.

- Writes: `openlmpd_liquid_selected.tdb` (intermediate), `selected_tdb_sources.csv`

### Step 9b: `finalize_selected_tdb.py` - released TDB file

Turns the intermediate file into the released file `openlmpd_liquid_v1.0.tdb`, in the format of
the MatCalc open databases: header with version, purpose, license, use notes and a table of all
pairs; a reference code at every parameter (`REF:<source>`, `REF:SGTE-unary` for the pure
liquids); missing upper temperature limits set to 6000 K; element reference data of Dinsdale
(1991); a list of references at the end of the file. SGTE datasets cite the original assessment
together with the SGTE collection (Hallstedt 2025); datasets without a published reference are
given as unpublished work or report together with the SGTE collection.

- Reads: step 9, `benchmark/tdb_references.bib`
- Writes: `tdb/openlmpd_liquid/openlmpd_liquid_v1.0.tdb`

### Step 10: `verify_selected_tdb.py` - check of the TDB file

(1) The excess Gibbs energy of every pair from the released file is compared with its source
database on 11 compositions and 6 temperatures (800 to 3000 K). (2) All ternary and higher alloys
of `results_bestset.csv` are recalculated with the released file as one multicomponent database.

- Writes: `selected_tdb_verification.txt` (published version: 0 J/mol and 4.95e-7 N/m)

`check_tdb_read.py` (not part of `run_all.py`) opens the released file with pycalphad, reports the
number of elements, pairs, parameters and functions, runs one test calculation and lists warnings.
Run it from `benchmark/results/`.

### Step 11: `paper_numbers/ternary_summary.py` - ternary table

Summary of the ternary systems: liquid set, best combination of assessed descriptions and every
multicomponent database as a whole (flag T: database contains ternary liquid parameters).

- Writes: `ternary_summary.csv` (Table 3 of the paper)

## 5. Scripts for the numbers of the paper (`paper_numbers/`)

Run from the folder `benchmark/`. They do not change the results of steps 1 to 10.

| Script | Output | Use in the paper |
|---|---|---|
| `paper_numbers_bestof.py` | `results/paper_numbers_bestof.txt` (redirect the output) | all numbers of the binary, ternary and multicomponent results and the accuracy table |
| `constrained_ternary.py` | `results/constrained_ternary.csv` | ternary systems with pairs without binary data: best combinations with the binary pairs fixed |
| `constrained_multi.py` | `results/constrained_multi.csv` | Ni85Cu5Fe5Sn5 and Vit106a: all combinations for the pairs without data, including the ideal solution (effect of missing interactions) |
| `paper_numbers_ternary.py` | printed | numbers of the ternary and higher alloys in text and tables |
| `ternary_summary.py` | `results/ternary_summary.csv` | step 11 |

## 6. Output files

All files in `benchmark/results/` are written by the scripts and should not be edited by hand.
Units: surface tension in N/m, temperature in K, dsigma/dT in N/(m K), RMSE in N/m, MAPE in %.
`dT` is the temperature above T_L (0, 100 or 200 K). The columns of every file are described in
`results/README.md`.

| File | Step | Content |
|---|---|---|
| `unique_liquid.json`, `unique_liquid_summary.csv` | 1 | groups of identical liquid descriptions per pair (148 pairs) |
| `excluded_associate_liquids.csv` | 1 | 11 datasets with associate liquids |
| `all_calculations.csv` | 2, 3 | every binary entry with every candidate (1229 rows) |
| `best_database_per_system.csv` | 3 | selected description per binary system (25 systems) |
| `sigma_T_comparison.csv` | 3 | measured and calculated dsigma/dT (134 correlations) |
| `results_allcombos.csv`, `allcombos_summary.csv` | 4 | all combinations of the ternary systems |
| `best_liquid_per_pair.csv` | 5 | the OpenLMPD liquid set (37 pairs) |
| `bestof_multi_combinations.csv` | 5 | combinations evaluated in the multicomponent stage |
| `results_bestset.csv` | 5 | ternary and higher alloys with the liquid set |
| `evaluation_results.csv` | 6 | main result table (513 rows) |
| `robustness_summary.json` | 7 | strategies and pure-element rule |
| `results_ternarydb.csv` | 8 | ternary alloys with complete multicomponent databases |
| `openlmpd_liquid_selected.tdb` (not in the repository), `selected_tdb_sources.csv` | 9 | intermediate TDB file and its sources |
| `selected_tdb_verification.txt` | 10 | check of the TDB file |
| `ternary_summary.csv` | 11 | ternary table |
| `constrained_ternary.csv`, `constrained_multi.csv`, `paper_numbers_bestof.txt` | paper_numbers | numbers of the paper |

## 7. Using a newer OpenLMPD release or other databases

- **New data:** change `OPENLMPD_JSON` in `openlmpd/paths.py` to the new file and run
  `run_all.py`. New binary or ternary systems are picked up automatically. If a new system
  contains a pair that has no SGTE dataset in `tdb/binary/`, add the datasets of this pair from
  the SGTE collection (supplementary data of Hallstedt 2025) with their original file names.
- **New pure-element sources:** if a new study belongs to an existing research group, add it to
  the group table in `openlmpd/pure_reference.py` (and to `pure_reference_groups.md`).
- **Other databases:** a further multicomponent database is added to `tdb/multicomponent/` and to
  the list `MULTI` in `unique_liquid.py`, `evaluate_all.py` and `build_selected_tdb.py`. It must be
  readable by pycalphad 0.9.2 (the changes needed for the MatCalc databases are described in
  `tdb/multicomponent/NOTICE.md`).
- **Exceptions:** systems that cannot be described by the Butler model (e.g. melts with a liquid
  miscibility gap) are listed in `EXCEPTIONS` in `select_bestof.py`, with the database to be used
  instead.

## 8. Known limitations

- The liquid set is selected against surface tension data. It is an empirically optimized basis
  for prediction, not a thermodynamic validation of the assessments, and it may favor descriptions
  that compensate errors of the surface model or of the pure-element data.
- The temperature coefficient is reproduced in sign, but not quantitatively.
- Melts with a liquid miscibility gap (Cu-Fe-Mo) are outside the validity range of the model. The
  solver also returns a surface tension for an unstable liquid; the stability of the bulk liquid
  has to be checked separately.
- Oxygen and sulfur are not described.

## 9. History

- **2026-12-06:** released TDB file `openlmpd_liquid_v1.0.tdb` (steps 9b and 10); OpenLMPD
  surface tension v1.0 with the field `duplicate_of` (12 repeated correlations are no longer used).
- **2026-12-05:** selection in three stages (`select_bestof.py`, replaces `select_best_liquid.py`);
  correction of the Muggianu extrapolation in `all_combinations.pair_xs` (before, every pair term
  of a ternary or higher alloy was divided by x_a + x_b). Binary results were not affected.
- The pipeline was developed for OpenLMPD v0.7 to v0.9 and run on v0.11 (identical content to v1.0
  for the entries used, apart from the `duplicate_of` flags).
