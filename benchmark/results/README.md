# Benchmark results

Outputs of the benchmark pipeline (`../README.md`), run on OpenLMPD surface tension v1.0. All
files are written by the scripts; do not edit them by hand. `python benchmark/run_all.py` reproduces
them exactly.

Units: surface tension in N/m, temperature in K, dsigma/dT in N/(m K), RMSE in N/m, MAPE in %.
`dT` is the temperature above T_L (0, 100 or 200 K). `pure_source` is the level of the pure-element
rule used for the entry: `same study`, `same group`, `reference group`, `fallback`.

| File | Step | Rows | Content | Columns |
|---|---|---|---|---|
| `unique_liquid.json` | 1 | - | For every binary pair: groups of databases with identical excess Gibbs energy of the liquid. | {pair: [{representative, members[], ideal}]} |
| `unique_liquid_summary.csv` | 1 | 148 | Number of candidates and different descriptions per pair. | `binary`, `candidates_with_liquid`, `unique_descriptions`, `includes_ideal` |
| `excluded_associate_liquids.csv` | 1 | 11 | Datasets excluded because of an associate liquid model. | `binary`, `dataset`, `liquid_species` |
| `all_calculations.csv` | 2, 3 | 1229 | Every binary entry with every candidate database (incl. IDEAL). `entry_key`: OpenLMPD id; `x_A`: mole fraction of the first element of `system`; `sigma_L_fit`, `sigma_T_fit`: linear fit of the calculated values. | `system`, `entry_key`, `x_A`, `T_L`, `database`, `db_type`, `sigma_T_fit`, `sigma_L_fit`, `sigma_T_exp`, `sigma_calc_0`, `sigma_calc_100`, `sigma_calc_200`, `sigma_exp_0`, `sigma_exp_100`, `sigma_exp_200`, `pure_source` |
| `best_database_per_system.csv` | 3 | 25 | Selected (best assessed) description per binary system; `ideal_rmse` for comparison. | `system`, `best_database`, `best_rmse`, `ideal_rmse`, `n_candidates` |
| `sigma_T_comparison.csv` | 3 | 134 | Measured and calculated temperature coefficient with the selected description. | `system`, `entry_key`, `x_A`, `sigma_T_exp`, `sigma_T_best_db`, `best_db` |
| `plot_data.json` | 2 | - | Intermediate data of step 2 (before the ideal solution was added); not used by later steps. | - |
| `results_allcombos.csv` | 4 | 19170 | Ternary entries with every combination of binary descriptions. `combo_desc`: pair=description for the three pairs. | `system`, `combo_id`, `combo_desc`, `entry_id`, `pure_source`, `dT`, `T`, `sigma_calc`, `sigma_exp` |
| `allcombos_summary.csv` | 4 | 8 | Per ternary system: number of combinations, best, median and worst RMSE, best combination. | `system`, `entries`, `combinations`, `rmse_best`, `rmse_median`, `rmse_worst`, `best_combination` |
| `best_liquid_per_pair.csv` | 5 | 37 | The OpenLMPD liquid set: selected description per pair, identical databases, basis of the selection and RMSE on that basis. | `pair`, `selected`, `identical_databases`, `basis`, `rmse_basis` |
| `bestof_multi_combinations.csv` | 5 | 693 | Combinations evaluated in the multicomponent stage. | `entry`, `free_pairs`, `rmse`, `mape` |
| `results_bestset.csv` | 5 | 111 | All ternary and higher alloys with the liquid set (Cu-Fe-Mo: mc_fe, column `set`). | `type`, `system`, `entry_id`, `pure_source`, `dT`, `T`, `sigma_calc`, `sigma_exp`, `set` |
| `evaluation_results.csv` | 6 | 513 | Main result table: binary alloys with the selected description per system, ternary and higher alloys with the liquid set. | `type`, `system`, `entry_id`, `pure_source`, `dT`, `T`, `sigma_calc`, `sigma_exp`, `description` |
| `robustness_summary.json` | 7 | - | `loo`: leave-one-out test; `strategies`: one source for all systems vs. selected, median and worst description; `per_system`: the same per system; `pure_rule_control`: pure-element rule vs. median of all sources vs. reference group. Each with number of points, RMSE and MAPE. | - |
| `results_ternarydb.csv` | 8 | 111 | Ternary alloys with complete multicomponent databases (including ternary parameters). | `db_name`, `system`, `entry_id`, `pure_source`, `dT`, `T`, `sigma_calc`, `sigma_exp` |
| `openlmpd_liquid_selected.tdb` | 9 | - | Intermediate TDB file of the liquid set (written by pycalphad; not in the repository). The released file is `tdb/openlmpd_liquid/openlmpd_liquid_v1.0.tdb`. | - |
| `selected_tdb_sources.csv` | 9 | 37 | Source and number of parameters of every pair of the TDB file. | `pair`, `source`, `identical_databases`, `basis`, `n_parameters` |
| `selected_tdb_verification.txt` | 10 | - | Check of the released TDB file against the sources and against `results_bestset.csv`. | - |
| `ternary_summary.csv` | 11 | 8 | Ternary table of the paper (liquid set, best combination, multicomponent databases; T: with ternary parameters). | `system`, `points`, `bestof_desc`, `bestof_rmse`, `bestof_mape`, `B_desc`, `B_rmse`, `B_mape`, `B_n_combinations`, `COST507`, `mc_al_v2036-utf`, `mc_fe_pycalphad`, `mc_ni_v2036`, `used` |
| `constrained_ternary.csv` | paper_numbers | 48 | Ternary systems with pairs without binary data: ranked combinations with fixed binary pairs. | `system`, `rank`, `rmse`, `mape`, `combination` |
| `constrained_multi.csv` | paper_numbers | 3056 | Ni85Cu5Fe5Sn5 and Vit106a: all combinations for the pairs without data (including ideal). | `entry`, `combo_id`, `free_pairs`, `rmse`, `mape` |
| `paper_numbers_bestof.txt` | paper_numbers | - | All numbers of the paper that depend on the selection procedure. | - |
