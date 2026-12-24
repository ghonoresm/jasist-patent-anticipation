# Data

The patent-level files are not stored in this repository. They are deposited in Zenodo:

Pinto, P. E., & Honores-Marín, G. (2026). *Bidirectional Semantic Novelty and Patent Anticipation: USPTO Patent-Level Data across Green Technologies, Biotechnology and Key Enabling Technologies* (Version 1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25607422

Download and extract `JASIST_Zenodo_Data_v1.0.0_final.zip` anywhere (for instance into this folder, which git ignores) and pass its path to the launcher with `--datos`. The layout is:

```
JASIST_Zenodo_Data_v1.0.0/
├── patent_level/{baseline, w3_k50, w7_k50, w5_k10, w5_k100}/patentes_cuatro_metricas.csv.gz
├── replication_inputs/baseline_run/{filing, granted}/patentes_pareadas_*_todos_k50.csv.gz
├── classifications/{green, biotechnology, ket}/
├── aggregated_results/   (same files as results/ in this repository)
└── documentation/
```

| Needed for | File |
|---|---|
| Figure 3; step 21; Tables 3 and 4 | `patent_level/baseline/patentes_cuatro_metricas.csv.gz` |
| Table 5; Appendix Tables B6 to B8; Figures 4 and 5d | the four sensitivity folders of `patent_level/` |
| Figure B1; contraste_kelly.py (Appendix Table B3); step 03 | `replication_inputs/baseline_run/filing/` and `granted/` |
| KET categories (step 03, jasist.py) | `classifications/ket/patentes_ket.csv.gz` |

PatentsView bulk tables and the external measures of Arts et al. and Kelly et al. must be obtained from their providers (see `docs/external_data_sources.md`).
