# Measuring Patent Anticipation: replication code

Code, aggregated results and figures for the article **"Measuring Patent Anticipation: Filing and Grant Clocks, Technology Mix, and Bidirectional Semantic Novelty"** by Pablo E. Pinto and Guillermo Honores-Marín (research manuscript).

| | |
|---|---|
| Code (this repository) | https://github.com/ghonoresm/jasist-patent-anticipation, version 1.0.0, MIT license |
| Software DOI | https://doi.org/10.5281/zenodo.25612930 (version 1.0.0); all versions: https://doi.org/10.5281/zenodo.25612929 |
| Patent-level data | https://doi.org/10.5281/zenodo.25607422, version 1.0.0, CC BY 4.0 |
| Article | Unpublished manuscript. No publication DOI is listed for this version. |

## Contents

1. [Project](#1-project)
2. [Authors and affiliations](#2-authors-and-affiliations)
3. [Scientific description](#3-scientific-description)
4. [Objectives and research questions](#4-objectives-and-research-questions)
5. [Methodological contributions](#5-methodological-contributions)
6. [Measures](#6-measures)
7. [Data sources](#7-data-sources)
8. [Temporal and technological coverage](#8-temporal-and-technological-coverage)
9. [Repository structure](#9-repository-structure)
10. [Computational requirements](#10-computational-requirements)
11. [Python and R dependencies](#11-python-and-r-dependencies)
12. [Installing the environment](#12-installing-the-environment)
13. [Run order](#13-run-order)
14. [Windows PowerShell commands](#14-windows-powershell-commands)
15. [Scripts, tables and figures](#15-scripts-tables-and-figures)
16. [Parameters, seeds and configurations](#16-parameters-seeds-and-configurations)
17. [Expected results for validation](#17-expected-results-for-validation)
18. [Downloading the data from Zenodo](#18-downloading-the-data-from-zenodo)
19. [External sources](#19-external-sources)
20. [Limits of reproducibility](#20-limits-of-reproducibility)
21. [How to cite](#21-how-to-cite)
22. [Licenses and attributions](#22-licenses-and-attributions)
23. [Contact](#23-contact)

## 1. Project

Text indicators of anticipation flag inventions that later patents moved toward. This repository holds the scripts that build such an indicator from patent abstracts, compare it under two dating conventions and five specifications, contrast it with two published text indicators, and test for structural breaks by technology domain. It also holds every aggregated output behind the tables and figures of the article, and a launcher (`ejecutar_jasist.py`) that redraws the 18 figures of the article and its Supplementary Material.

Three levels of reproduction are supported:

| Level | What it reproduces | Needs |
|---|---|---|
| 1. Figures | All 18 figures | This repository (16 figures); the Zenodo deposit for Figure 3 and Figure B1 |
| 2. Statistics | Tables 2 to 8 and Appendix Tables B1 to B8 from patent-level scores, without recomputing embeddings | The Zenodo deposit; the two external sources for the external comparisons |
| 3. Full rebuild | Everything from the PatentsView bulk files | PatentsView, the IPC concordances, PatentSBERTa, a GPU or many CPU hours, a workstation |

All 18 figures were regenerated from these files. Section 17 describes the checks on numerical results. Repeating the external comparisons also requires the two original third-party sources. Level 3 is documented but was not repeated for the release: the embeddings and the five novelty runs are expensive and the deposited patent-level files are their outputs.

## 2. Authors and affiliations

- **Pablo E. Pinto** (corresponding author), Rectoría, Universidad Santo Tomás, La Serena, Chile. ORCID [0000-0001-9818-2700](https://orcid.org/0000-0001-9818-2700).
- **Guillermo Honores-Marín**, Escuela de Ingeniería, Doctorado en Sistemas de Ingeniería, Universidad Católica del Norte, Coquimbo, Chile. ORCID [0009-0006-3745-2379](https://orcid.org/0009-0006-3745-2379).

## 3. Scientific description

Using PatentSBERTa embeddings of US patent abstracts, the study measures, for each patent, its distance from its closest earlier patents (backward novelty), its distance from its closest later patents (forward novelty), and their difference, anticipation (ΔN), which is positive when later patents are closer than earlier ones. On 1.26 million patent-domain pairs in Green technologies, Biotechnology and Key Enabling Technologies (KET), dating the same patents by grant instead of filing barely changes either component but keeps only 52% to 54% of the top decile of anticipation. A variance decomposition explains why: the two components correlate at 0.95 to 0.99, so their difference keeps 1% to 5% of their variance, and the clock shift equals 39% to 60% of what remains.

## 4. Objectives and research questions

1. How much does the dating convention (filing or grant date) change the ranking of patents by anticipation, and why? (H1, Sections 4.1 and 4.2.)
2. Does that sensitivity depend on window length and number of neighbors, and how far does anticipation agree with published text indicators? (Section 4.2.)
3. Do structural breaks in cohort anticipation coincide across domains, and is the movement of an aggregate field such as KET within-category or compositional? (H2 and H3, Sections 4.3 and 4.4.)

## 5. Methodological contributions

- A date-exact, nearest-neighbor construction of backward and forward novelty with a fixed candidate budget per anniversary year, so that scores do not depend on window size.
- A paired comparison of filing and grant clocks on the same patents, with retention of top deciles defined within domain and cohort.
- A variance decomposition of the clock shift that explains the fragility of difference indicators and orders sensitivity across specifications.
- Structural-break tests with AR(1) bootstrap p-values, cross-domain interaction models and an exact shift-share decomposition of the KET aggregate.

## 6. Measures

For a focal patent *i* dated *t*, the backward window holds patents of the same domain dated in the five years before *t*, and the forward window those dated in the five years after, cut at exact anniversary dates. From each anniversary year 200 candidates are drawn, the *k* = 50 most similar are kept, and five draws are averaged.

- Backward novelty: `N_back = 1 − mean cosine similarity to the k nearest earlier patents`
- Forward novelty: `N_fwd = 1 − mean cosine similarity to the k nearest later patents`
- Anticipation: `ΔN = N_back − N_fwd`
- Kelly-type ratio (robustness): `KR = log(mean forward cosine / mean backward cosine)` on the same neighbors
- Filing clock: patents and windows dated by application date (main specification). Grant clock: by grant date.

Variable definitions and units are in `docs/data_dictionary.md` and in the `data_dictionary.csv` of the Zenodo deposit.

## 7. Data sources

| Source | Use | Redistributed here |
|---|---|---|
| PatentsView bulk tables (USPTO), downloaded 25 July 2025 | Abstracts, dates, IPC symbols, document types | No |
| IPC Green Inventory (WIPO) | Green domain (Appendix Table A1) | Code list in the Zenodo deposit |
| Biotechnology IPC list (authors' categorization following Frietsch et al., 2017, and Lhuillery et al., 2025) | Biotechnology domain (Appendix Table A2) | Code list in the Zenodo deposit |
| KET concordance (Frietsch et al., 2017; European Commission KETs Observatory) | Six KET categories (Appendix Table A3) | Code list in the Zenodo deposit |
| PatentSBERTa, AI-Growth-Lab/PatentSBERTa, revision 3ff1d553 | 768-dimensional abstract embeddings | No (Hugging Face) |
| Arts, Hou & Gomez (2020), Zenodo record 3515985, version 1 | External comparison (Section 4.2) | No |
| Kelly, Papanikolaou, Seru & Taddy, extended data, release of 29 September 2023 | External comparison (Section 4.2) | No |

See `docs/external_data_sources.md` for file names, hashes and the columns used.

## 8. Temporal and technological coverage

- Comparison stock: utility patents filed 1976 to 2018.
- Filing cohorts scored and analyzed: 1985 to 2013 (1,262,231 patent-domain pairs); grant cohorts: 1985 to 2020 (1,706,660 pairs); both clocks: 1,257,302 pairs (Green 431,704; Biotechnology 177,374; KET 648,224).
- Common sample of the five specifications: 1,050,958 pairs, filing cohorts 1985 to 2011.
- Domains: Green technologies, Biotechnology and the six KET categories (advanced manufacturing technologies, advanced materials, industrial biotechnology, micro- and nanoelectronics, nanotechnology, photonics). A patent can belong to more than one domain.

## 9. Repository structure

```
jasist-patent-anticipation/
├── README.md                    this file
├── LICENSE                      MIT license (code)
├── CITATION.cff                 citation metadata
├── .zenodo.json                 metadata for the Zenodo software archive
├── requirements.txt             all Python packages (levels 1 to 3)
├── requirements_figures.txt     packages for levels 1 and 2
├── indice_scripts.csv           run order, MD5 hashes, inputs, outputs and items (Appendix Table C1)
├── ejecutar_jasist.py           launcher that redraws the figures
├── verificar_repositorios.py    integrity and validation checks
├── SHA256SUMS.txt               SHA-256 of every file in the repository
├── scripts/                     the 25 steps of Appendix Table C1, original names
├── auxiliares/                  co-author working scripts kept for traceability
├── results/                     aggregated outputs (the folder called respaldo/ in Appendix C)
│   ├── analisis_v6/             outputs of step 03 for the base run
│   ├── paso21/                  outputs of step 21 (Tables 4, 5, B4 to B8)
│   ├── sensibilidad/            outputs of sensibilidad.py and step 19
│   ├── externos/                outputs of jasist.py, steps 15 and 17
│   ├── figura3/                 values plotted in Figure 3
│   ├── validation/              expected values used by verificar_repositorios.py
│   ├── comparacion_relojes.csv  Table 3
│   ├── contraste_kelly.csv      Appendix Table B3
│   └── corridas_cohortes.csv    input of Figure B7 (step 04)
├── figures/
│   ├── manuscript/              Figures 1 to 6 (PNG and SVG)
│   └── supplementary/           Figures B1 to B12
├── data/README.md               where the patent-level data are and how to place them
└── docs/                        replication guide, methods, data dictionary, mappings, sources
```

## 10. Computational requirements

| Level | Time | Memory | Hardware |
|---|---|---|---|
| 1, from this repository | about 15 seconds | 2 GB | Any laptop |
| 1, all 18 figures with the Zenodo data | about 30 seconds | 4 GB | Any laptop |
| 2, step 21 (independent recomputation) | about 10 minutes | 7 GB | Any laptop |
| 2, step 03 (cohorts, breaks, bootstrap with 999 replications) | not timed for the release | 8 GB or more | Any laptop |
| 3, embeddings (step 0b) | not timed for the release | not measured | GPU recommended |
| 3, one novelty run (step 02) | not timed for the release | not measured | Workstation |

Times for level 1 were measured on a two-core Linux container; the time and memory of step 21 are those recorded by the authors.

## 11. Python and R dependencies

- Python 3.10 or later (levels 1 and 2 tested with Python 3.13, numpy 2.5, pandas 3.0, scipy 1.18, matplotlib 3.11).
- Levels 1 and 2: numpy, pandas, scipy, matplotlib (`requirements_figures.txt`).
- Level 3: also sentence-transformers 5.1.2, torch and faiss-cpu (`requirements.txt`).
- R 4.x with data.table, for step 0a (KET assignment) only.

## 12. Installing the environment

```powershell
cd C:\path\to\jasist-patent-anticipation
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements_figures.txt
```

On macOS or Linux use `source .venv/bin/activate`. For level 3, install `requirements.txt` instead.

## 13. Run order

The complete run order, with the inputs, outputs and paper items of each step, is in `indice_scripts.csv` and Appendix Table C1. In brief:

| Block | Steps | What they do |
|---|---|---|
| A. Data and novelty | 0a, 0b, 02, 01b, 02 --familias, 02s | KET assignment, embeddings, novelty under both clocks, family audit, sensitivity runs |
| B. Analysis | 03, 04, contraste_kelly, sensibilidad, 19, jasist.py, 15, 16, 17, 21 | Cohorts, breaks, interactions, KET composition, thresholds, Kelly-type ratio, specifications, external measures, independent recomputation |
| C. Figures | 08, figuras_1_2_jasist, 20, 22, 23, 24, 25, 26 | Figures of the article and the supplement |

Step 21 recomputes every number of Tables 4 and 5, Appendix Tables B4 to B8 and the corresponding text from the patent-level files. `docs/replication_guide.md` gives every command, level by level.

## 14. Windows PowerShell commands

Level 1, figures from this repository only (Figures 1, 2, 4, 5, 6 and B2 to B12):

```powershell
python -X utf8 .\ejecutar_jasist.py --respaldo --abrir
```

Level 1, all 18 figures, with the Zenodo deposit extracted to `D:\JASIST_Zenodo_Data_v1.0.0`:

```powershell
python -X utf8 .\ejecutar_jasist.py --todas --datos "D:\JASIST_Zenodo_Data_v1.0.0" --abrir
```

Selected figures, listing and integrity check:

```powershell
python -X utf8 .\ejecutar_jasist.py --figuras 3 B1 --datos "D:\JASIST_Zenodo_Data_v1.0.0"
python -X utf8 .\ejecutar_jasist.py --listar
python -X utf8 .\ejecutar_jasist.py --verificar
```

Each run writes to a new time-stamped folder under `output\` (or `--salida`), with a report (`ejecucion_informe.md`, `ejecucion_figuras.csv`) of what was generated and what is pending. Nothing in the repository or in the data is overwritten.

Level 2, independent recomputation (step 21) from the Zenodo deposit:

```powershell
$Z = "D:\JASIST_Zenodo_Data_v1.0.0\patent_level"
python -X utf8 .\scripts\21_verificacion_independiente.py `
  --base "$Z\baseline\patentes_cuatro_metricas.csv.gz" --w3 "$Z\w3_k50\patentes_cuatro_metricas.csv.gz" `
  --w7 "$Z\w7_k50\patentes_cuatro_metricas.csv.gz" --k10 "$Z\w5_k10\patentes_cuatro_metricas.csv.gz" `
  --k100 "$Z\w5_k100\patentes_cuatro_metricas.csv.gz" `
  --arts "C:\sources\patent_text_measures.zip" --kpst "C:\sources\PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip" `
  --paso03 .\scripts\03_comparar_cuatro_metricas_v6.py --out .\output\verificacion_independiente
```

Validation of a local copy of both repositories against the expected values:

```powershell
python -X utf8 .\verificar_repositorios.py --raiz . --zenodo "D:\JASIST_Zenodo_Data_v1.0.0" --recalcular --abrir
```

## 15. Scripts, tables and figures

The full mapping is in `docs/figure_table_mapping.csv`. Figures:

| Figure | Script | Launcher group | Input |
|---|---|---|---|
| 1, 2 | `26_figuras_1_2.py` | default, `--respaldo` | none (counts and dates written in the script) |
| 3 | `24_figura_reloj.py` | `--todas` | Zenodo `patent_level/baseline` |
| 4, B9 | `21_verificacion_independiente.py`, `22_figuras_revision.py` | `--respaldo` | `results/paso21` |
| 5, 6, B11 | `25_figuras_quiebres_ket.py` (with 03 and 21) | `--respaldo` | `results/analisis_v6`, `results/paso21/quiebres_por_spec.csv` |
| B1 | `03_comparar_cuatro_metricas_v6.py`, `08_figuras_paper.py --filing` | `--todas` | Zenodo `replication_inputs/baseline_run/filing` |
| B2 to B6, B8 | `03_comparar_cuatro_metricas_v6.py`, `08_figuras_paper.py` | `--respaldo` | `results/analisis_v6` |
| B7 | `04_diagnostico_familias.py`, `08_figuras_paper.py --corridas-cohortes` | `--respaldo` | `results/corridas_cohortes.csv` |
| B10 | `jasist.py`, `23_figura_resumen_JASIST.py` | `--respaldo` | `results/analisis_v6`, `results/externos/relojes_pareados.csv` |
| B12 | `figuras_1_2_jasist.py` | `--respaldo` | none (counts written in the script) |

`figuras_1_2_jasist.py` draws the pipeline diagram, Appendix Figure B12 (it writes `jasist_figure_1_pipeline.png`, which the launcher renames `jasist_figure_B12_pipeline.png`). Figures 1 and 2 of the article are drawn by `26_figuras_1_2.py`. Tables: Table 3 is `results/comparacion_relojes.csv` (step 03); Tables 4 and 5 and Appendix Tables B4 to B8 come from `results/paso21` (step 21); Table 6 from `results/analisis_v6/bai_perron_regimenes.csv`; Table 7 from `ket_shift_share.csv`; Appendix Table B3 from `results/contraste_kelly.csv`.

## 16. Parameters, seeds and configurations

| Parameter | Value |
|---|---|
| Embedding model | PatentSBERTa, AI-Growth-Lab/PatentSBERTa, revision 3ff1d553, 768 dimensions, L2-normalized |
| Similarity | Cosine |
| Window | 5 years per direction, exact anniversary dates |
| Candidates | 200 per anniversary year, 1,000 per direction and draw |
| Neighbors | k = 50 |
| Draws | 5, seed 20261130 |
| Near-duplicate threshold | cosine ≥ 0.95 removed (0.90 in the robustness run of step 04) |
| Document types | utility |
| Breaks | Bai-Perron, trimming 0.15 (0.20 as check), up to 5 breaks, AR(1) bootstrap with 999 replications, seed 20261201 |

The five specifications of Section 3.3:

| Specification | Window per direction | k | Candidates per year | Candidates per direction |
|---|---|---|---|---|
| Baseline | 5 years | 50 | 200 | 1,000 |
| w5_k10 | 5 years | 10 | 200 | 1,000 |
| w5_k100 | 5 years | 100 | 200 | 1,000 |
| w3_k50 | 3 years | 50 | 333 | 999 |
| w7_k50 | 7 years | 50 | 143 | 1,001 |

## 17. Expected results for validation

`results/validation/expected_values.csv` lists the values reported in the article, the values recomputed from the deposited files, the tolerance and the status. For release 1.0.0 all 45 reported values checked are within tolerance, for example:

| Domain | Pairs | Spearman, ΔN | Top decile retained (%) | Correlation of components | Clock shift / Var(ΔN) (%) |
|---|---|---|---|---|---|
| Green | 431,704 | 0.699 | 52.2 | 0.951 | 59 |
| Biotechnology | 177,374 | 0.685 | 54.4 | 0.966 | 39 |
| KET | 648,224 | 0.679 | 52.3 | 0.989 | 60 |

The launcher generates all 18 figures. Fonts, rendering libraries and plotting software can change the pixel dimensions and appearance of the regenerated images. Compare the underlying numerical values using the verification commands in Section 14.

The 45 reference values comprise three sample counts and 42 statistics in Tables 3 and 4. The --recalcular option checks the latter 42 values from the baseline scores. The .gitattributes file preserves line endings to keep the file checksums stable across systems.

## 18. Downloading the data from Zenodo

1. Download `JASIST_Zenodo_Data_v1.0.0_final.zip` from https://doi.org/10.5281/zenodo.25607422.
2. Extract it, for instance to `D:\JASIST_Zenodo_Data_v1.0.0`.
3. Check it: `python -X utf8 .\verificar_repositorios.py --raiz . --zenodo "D:\JASIST_Zenodo_Data_v1.0.0"`.
4. Pass the folder to the launcher or the scripts with `--datos` or the file arguments shown above. The compressed `.csv.gz` files are read directly; there is no need to decompress them.

`data/README.md` describes the layout.

## 19. External sources

The external comparisons (Section 4.2, Appendix Tables B4 and B5, Figures 4d and B9) need two files that are not redistributed:

- Arts, Hou & Gomez (2020), `patent_text_measures.zip`, Zenodo record 3515985, version 1, SHA-256 `0c4f74ec176442f007f34d419bf290b217802181e7e80388e1dafb4ca54a703e`.
- Kelly et al. (2023), `PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip`, release of 29 September 2023, SHA-256 `eeaca277bbf71f8e9905df9f55f6051ee7a370313d8786172be40c48d3d48b8c`.

Their aggregated outputs are in `results/externos` and `results/paso21`, so the figures do not need them.

## 20. Limits of reproducibility

- The embeddings are not redistributed; they are recomputed from PatentsView with step 0b. Floating-point results of the encoder can differ slightly across hardware and library versions, so a full rebuild reproduces the rankings closely but not bit for bit.
- The PatentsView bulk files change over time; the study used the tables downloaded on 25 July 2025.
- Step 02 sampling depends on the order of the stock; the deposited patent-level files are the reference outputs.
- The four sensitivity runs were produced once with `02s_ventanas.py` and were not repeated for the release.
- `20_figura.py` and the scripts in `auxiliares/` are kept for traceability and are not needed to reproduce the article.

## 21. How to cite

Please cite the article and, when you use them, the data and the code:

- Pinto, P. E., & Honores-Marín, G. (2026). Measuring patent anticipation: Filing and grant clocks, technology mix, and bidirectional semantic novelty. [Unpublished manuscript].
- Pinto, P. E., & Honores-Marín, G. (2026). *Bidirectional semantic novelty and patent anticipation: USPTO patent-level data across green technologies, biotechnology and key enabling technologies* (Version 1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25607422
- Pinto, P. E., & Honores-Marín, G. (2026). *jasist-patent-anticipation: Replication code for measuring patent anticipation* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25612930

`CITATION.cff` holds the same information in machine-readable form.

## 22. Licenses and attributions

- Code in this repository: MIT license (`LICENSE`).
- Aggregated results and figures in this repository, and the Zenodo data deposit: Creative Commons Attribution 4.0 International (CC BY 4.0).
- Patent data: PatentsView (USPTO); users should follow the PatentsView terms of use and cite it.
- PatentSBERTa (Bekamiri, Hain & Jurowetzki, 2024), under the terms given on its Hugging Face model page.
- The external measures of Arts et al. and Kelly et al. remain under the terms of their providers and are not included.

## 23. Contact

Pablo E. Pinto, ppintoc@santotomas.cl. Questions about the code can also be opened as GitHub issues.
