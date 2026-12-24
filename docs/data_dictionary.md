# Data dictionary

The full dictionary of the patent-level files, with types, units, ranges and sources, is `data_dictionary.csv` in the Zenodo deposit. The main variables are:

## patentes_cuatro_metricas.csv (one row per patent-domain pair and run)

| Variable | Description | Type | Unit or range |
|---|---|---|---|
| patent_id | USPTO patent number (PatentsView) | string | |
| domain | green, biotech or ket | string | |
| filing_date | application date | date (YYYY-MM-DD) | |
| granted_date | grant date | date (YYYY-MM-DD) | |
| backward_novelty_Wy_filing | backward novelty, filing clock, window of W years | float | 1 − cosine, about 0 to 1 |
| backward_novelty_Wy_granted | backward novelty, grant clock | float | same |
| forward_novelty_Wy_filing | forward novelty, filing clock | float | same |
| forward_novelty_Wy_granted | forward novelty, grant clock | float | same |
| delta_backward_minus_forward_filing | anticipation ΔN, filing clock | float | difference of the two novelties |
| delta_backward_minus_forward_granted | anticipation ΔN, grant clock | float | same |
| gap_filing_minus_granted | ΔN filing minus ΔN grant | float | |
| k | number of neighbors | integer | 10, 50 or 100 |
| candidate_count_per_direction_draw | candidates per direction and draw | integer | 999 to 1,001 |
| replicates | draws averaged | integer | 5 |
| seed | random seed | integer | 20261130 |

W is 5 in the base run and in the k = 10 and k = 100 runs, 3 or 7 in the window runs. Missing scores mean the patent's windows are incomplete under that clock.

## patentes_pareadas_<clock>_todos_k50.csv (base run, one clock)

Adds the window bounds (backward_date_from, forward_date_to), grant_lag_days, forward_similarity_5y, the standard deviations across draws, the number of near-duplicates excluded in each direction and doc_type.

## Aggregated results

Column names of the aggregated CSV files in `results/` follow the outputs of each step; the step that writes each file is listed in `indice_scripts.csv` and in `figure_table_mapping.csv`.
