# External data sources

None of these files is redistributed in this repository or in the Zenodo deposit. Obtain them from their providers and cite them.

| Source | File | Version or date | SHA-256 | Columns used | Used in |
|---|---|---|---|---|---|
| PatentsView (USPTO) bulk data | patent, application, abstract, IPC and inventor tables | downloaded 25 July 2025 | not recorded | patent_id, dates, abstract, IPC symbols, document type | Steps 0a, 0b, 02 |
| Arts, S., Hou, J., & Gomez, J. C. (2020). Natural language processing to identify the creation and impact of new technologies in patent text: Code, data, and new measures (Version 1) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.3515985 | `patent_text_measures.zip` | Version 1, published 13 November 2020 | 0c4f74ec176442f007f34d419bf290b217802181e7e80388e1dafb4ca54a703e (MD5 675a63980d9deb10eb2062da80a045ce) | patent, backward_cosine, forward_cosine | Steps 15, 17, 21; Section 4.2; Appendix Tables B4, B5; Figures 4d, B9 |
| Kelly, B., Papanikolaou, D., Seru, A., & Taddy, M. (2023). Measuring technological innovation over the long run: Extended data [Data set]. GitHub, repository KPSS2017/Measuring-Technological-Innovation-Over-the-Long-Run-Extended-Data | `PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip` | release of 29 September 2023 | eeaca277bbf71f8e9905df9f55f6051ee7a370313d8786172be40c48d3d48b8c | patent_num, lqsim05, filed_year | Steps 15, 17, 21; Section 4.2; Appendix Tables B4, B5; Figures 4d, B9 |
| PatentSBERTa (Bekamiri, Hain & Jurowetzki, 2024), Hugging Face model AI-Growth-Lab/PatentSBERTa | model weights | revision 3ff1d553c861d8f5bfd902333d97fc95eb6b4c8f | | | Step 0b |
| WIPO IPC Green Inventory, https://www.wipo.int/classifications/ipc/en/green_inventory/ | IPC code list | as listed in Appendix Table A1 | | | Step 0a, Green domain |
| Frietsch et al. (2017, Table A15), KETs Observatory (European Commission) | KET concordance | as listed in Appendix Table A3 | | | Step 0a, KET categories |

The aggregated outputs computed from the two external measures (coverage, rank correlations and top-decile overlaps) are included in `results/externos` and `results/paso21`; they contain no patent-level values of the external sources.
