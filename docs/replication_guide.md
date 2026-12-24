# Replication guide

This guide gives the commands that reproduce the article "Measuring Patent Anticipation: Filing and Grant Clocks, Technology Mix, and Bidirectional Semantic Novelty" at three levels. Commands are written for Windows PowerShell from the repository folder; on macOS or Linux replace `.\` with `./` and the backtick line continuation with `\`. `python -X utf8` keeps accented names and the symbol ΔN readable on Windows consoles.

Throughout, `$Z` is the extracted Zenodo deposit (https://doi.org/10.5281/zenodo.25607422) and `$EXT` a folder with the two external files of Section 19 of the README.

```powershell
$Z   = "D:\JASIST_Zenodo_Data_v1.0.0"
$EXT = "D:\external_sources"
```

## Level 1. Figures

| Command | Figures | Inputs |
|---|---|---|
| `python -X utf8 .\ejecutar_jasist.py` | 1, 2 | none |
| `python -X utf8 .\ejecutar_jasist.py --respaldo` | 1, 2, 4, 5, 6, B2 to B12 | `results/` |
| `python -X utf8 .\ejecutar_jasist.py --todas --datos $Z` | all 18 | `results/` and the Zenodo deposit |
| `python -X utf8 .\ejecutar_jasist.py --figuras 3 B1 --datos $Z` | 3, B1 | the Zenodo deposit |

The launcher copies `scripts/` to a temporary folder, runs each figure script there and writes the figures and a report to `output\<date_time>\`. Figures that cannot be drawn because an input is missing are listed as pending, with the input that is missing. A run never overwrites an earlier one. `--salida` changes the parent folder, `--resultados` points to another copy of the aggregated results (for instance `$Z\aggregated_results`), and `--abrir` opens the folder at the end.

Figures 1 and 2 are drawn by `26_figuras_1_2.py`. `figuras_1_2_jasist.py` draws only the pipeline diagram, Appendix Figure B12; its second output (`jasist_figure_2_clocks.png`) is the former clock diagram and is not used.

## Level 2. Statistics from the patent-level files

### Independent recomputation (step 21)

Recomputes Tables 4 and 5, Appendix Tables B4 to B8, the breaks and grant-lag slopes by specification, and the external agreement (about 10 minutes, 7 GB of memory):

```powershell
$P = "$Z\patent_level"
python -X utf8 .\scripts\21_verificacion_independiente.py `
  --base "$P\baseline\patentes_cuatro_metricas.csv.gz" `
  --w3 "$P\w3_k50\patentes_cuatro_metricas.csv.gz" --w7 "$P\w7_k50\patentes_cuatro_metricas.csv.gz" `
  --k10 "$P\w5_k10\patentes_cuatro_metricas.csv.gz" --k100 "$P\w5_k100\patentes_cuatro_metricas.csv.gz" `
  --arts "$EXT\patent_text_measures.zip" `
  --kpst "$EXT\PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip" `
  --paso03 .\scripts\03_comparar_cuatro_metricas_v6.py --out .\output\verificacion_independiente
```

Compare the outputs with `results/paso21` (same file names).

### Cohorts, breaks, interactions and KET (step 03)

Step 03 reads a run folder with uncompressed files. Prepare one from the deposit, then run the step:

```powershell
python -X utf8 .\verificar_repositorios.py --zenodo $Z --preparar-corrida .\output\corrida_base
python -X utf8 .\scripts\03_comparar_cuatro_metricas_v6.py --corrida .\output\corrida_base `
  --salida .\output\analisis_v6 --desde 1985 --recortes 0.15,0.20 --max-quiebres 5 --bootstrap-ar 999 `
  --cortes-post 2001,2008 --semilla 20261201 --inicio-categoria Nanotechnology=1997 `
  --n-min-bp-categoria 30 --n-min-composicion 30
```

Compare the outputs with `results/analisis_v6`. Table 3 is `comparacion_relojes.csv`, Table 6 `bai_perron_regimenes.csv`, Table 7 `ket_shift_share.csv` and Appendix Table B2 `ket_bai_perron_regimenes.csv`.

### Kelly-type ratio (Appendix Table B3)

```powershell
python -X utf8 .\scripts\contraste_kelly.py `
  --filing "$Z\replication_inputs\baseline_run\filing\patentes_pareadas_filing_todos_k50.csv.gz" `
  --granted "$Z\replication_inputs\baseline_run\granted\patentes_pareadas_granted_todos_k50.csv.gz" `
  --salida .\output\contraste_kelly.csv
```

### Paired clocks by KET category (jasist.py) and external measures (steps 15 to 17)

These steps read a prepared run folder (which `--preparar-corrida` also fills with a copy of `analisis_v6`) and the external archives. They were written for the co-author's folder layout; if a step does not find a file, pass its path explicitly (`--help` lists the options).

```powershell
python -X utf8 .\scripts\jasist.py --corrida .\output\corrida_base --ket .\output\corrida_base\patentes_ket.csv --salida .\output\externos
python -X utf8 .\scripts\17_muestra_comun.py --raiz .\output --corrida .\output\corrida_base `
  --arts "$EXT\patent_text_measures.zip" --kelly "$EXT\PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip"
```

### Automatic check

```powershell
python -X utf8 .\verificar_repositorios.py --raiz . --zenodo $Z --recalcular --abrir
```

`--recalcular` recomputes Tables 3 and 4 from the base run and compares them with `results/validation/expected_values.csv`.

## Level 3. Full rebuild

Only documented; it was not repeated for the release.

1. Download the PatentsView bulk tables (patent, application, abstracts, IPC, inventors). The study used the tables downloaded on 25 July 2025.
2. Assign domains: Green from the IPC Green Inventory (Appendix Table A1), Biotechnology from Appendix Table A2, KET with `Rscript scripts\filtrar_patentes_ket.R` (step 0a, Appendix Table A3), which writes `patentes_ket.csv`.
3. Encode the abstracts with `python scripts\pt_3_emb.py` (step 0b), once per input part; PatentSBERTa, AI-Growth-Lab/PatentSBERTa, revision 3ff1d553c861d8f5bfd902333d97fc95eb6b4c8f, sentence-transformers 5.1.2. Input and output names are set inside the script.
4. Score novelty (step 02):

   ```powershell
   python -X utf8 .\scripts\02_novedad_bidireccional_fecha_exacta_v4.py --fecha ambas --dominio todos --tipos utility `
     --k 50 --candidatos-por-anio 200 --replicas 5 --semilla 20261130 --umbral-duplicado 0.95 --umbral-caida 0.85
   ```

   Run it again with `--umbral-duplicado 0.90` for step 04.
5. Sensitivity runs: `python -X utf8 .\scripts\sensibilidad.py --raiz <Patents> --corrida <base run> --ejecutar` runs `02s_ventanas.py` with (window, k, candidates per year) = (5, 10, 200), (5, 100, 200), (3, 50, 333) and (7, 50, 143). Audit them with `19_auditoria.py --zips <folder>`.
6. Analysis and figures: steps 03, 04, contraste_kelly.py, jasist.py, 15 to 17, 21 and the launcher, as above.

`indice_scripts.csv` (Appendix Table C1) lists every step with its inputs, outputs and hashes.

## Notes

- The folder called `respaldo/` in Appendix Tables C1 and C8 is `results/` in this repository.
- `20_figura.py` is a superseded draft of the sensitivity figure, and `auxiliares/` holds working scripts; neither is needed.
- `02_novedad_bidireccional_fecha_exacta_v4_sin_densidad.py` differs from step 02 only in the `densidad` column and is kept for traceability.
