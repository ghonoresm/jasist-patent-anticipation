# Methodology

Summary of the procedures of Section 3 of the article. Parameters and sources are in Appendices A and C of the Supplementary Material.

## Data and domains

US utility patents from the PatentsView bulk tables (downloaded 25 July 2025), granted 1976 to 2024. Patents are assigned by IPC symbol to Green technologies (IPC Green Inventory, Appendix Table A1), Biotechnology (Appendix Table A2) and the six Key Enabling Technologies (KET, Appendix Table A3; step 0a). A patent may belong to several domains and KET categories; the unit of analysis is the patent-domain pair. Plant, reissue, design, statutory invention registration, T and X documents are excluded.

## Embeddings

Abstracts are encoded with PatentSBERTa (AI-Growth-Lab/PatentSBERTa, revision 3ff1d553c861d8f5bfd902333d97fc95eb6b4c8f; 768 dimensions; sentence-transformers 5.1.2). Vectors are L2-normalized, so inner products are cosine similarities.

## Bidirectional novelty

For a focal patent *i* dated *t*, the backward window holds patents of the same domain dated in the five years before *t* and the forward window those dated in the five years after, cut at exact anniversary dates. From each anniversary year 200 candidates are drawn (1,000 per direction), candidates with cosine similarity of 0.95 or more to the focal patent are removed as near-duplicates, and the k = 50 most similar remaining candidates are kept. Backward novelty is one minus their mean similarity in the backward window, forward novelty the same in the forward window, and anticipation ΔN their difference. Scores are averaged over five draws (seed 20261130).

## Two clocks

Every score is computed twice: dating patents and windows by application (filing clock, main specification) and by grant (grant clock). Filing cohorts 1985 to 2013 and grant cohorts 1985 to 2020 have complete windows within the 1976 to 2018 stock. The comparison uses the 1,257,302 pairs scored under both clocks, with Spearman correlations, sign changes and top-decile retention computed within domain, and deciles defined within domain and filing cohort on cohort-centered ΔN.

## Variance decomposition

With B and F the filing-minus-grant changes in backward and forward novelty, centered within domain and filing cohort, the clock shift of ΔN is B − F and Var(B − F) = Var(B) + Var(F) − 2Cov(B, F). Each shift variance is compared with the cross-sectional variance of the filing-clock score. The backward share of the shift is Var(B) / (Var(B) + Var(F)).

## Specifications and published measures

Four sensitivity runs change one setting at a time (k = 10 or 100 with five-year windows; three- or seven-year windows with k = 50 and 333 or 143 candidates per year). Comparisons use the 1,050,958 pairs scored under all five specifications and both clocks. The base pairs are matched by patent number to the measures of Arts, Hou and Gomez (2020) and Kelly et al. (2023), and top-decile overlaps are computed within domain and filing year.

## Breaks, contrasts and composition

Cohort medians, means and tail shares of ΔN are tested for breaks in level with the Bai-Perron procedure (trimming 0.15, up to five breaks, AR(1) bootstrap p-values with 999 replications). Cross-domain contrasts pool two domains with a Target × Post interaction (Post from 2001 or 2008), with and without a grant-lag control, errors clustered by filing cohort. KET counts are fractional; the KET median is recomputed with fixed category shares, and the change of the winsorized KET mean between regimes is split into within-category and composition terms (Kitagawa, 1955).
