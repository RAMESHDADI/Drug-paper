# Paper 2: Detecting litigation-driven reporting surges in FAERS

Code, data products and manuscript for:

> Ramesh D, Madhu. *Detecting litigation-driven reporting surges across the FDA Adverse Event Reporting System: a database-wide machine-learning approach with temporal validation.* Submitted to the Journal of Biomedical Informatics.

## What it does

1. Merges the legacy AERS and FAERS files (Kaggle dataset "FAERS Parsed") with the FDA quarterly ASCII files for 2024Q1 to 2025Q2, and removes duplicates in two stages: by case, then by a fuzzy key.
2. Builds the quarterly report count for every suspect ingredient × MedDRA Preferred Term pair with at least 20 reports, models the expected count, and flags surge quarters with an overdispersed Poisson rule. Runs of surge quarters form episodes, and a Poisson PELT change-point model is fitted to each pair.
3. Labels an episode as litigation-driven when lawyers (occupation code LW) sent at least 50% of its reports. It then trains a gradient-boosting classifier on 29 features that do **not** use reporter occupation. Validation is grouped 5-fold cross-validation on episodes up to 2022Q4, plus a temporal test on episodes from 2023Q1 to 2025Q2.
4. Measures how many disproportionality signals (ROR lower 95% limit > 1, at least 3 reports) are lost when lawyer reports, surge reports or predicted-litigation episodes are removed.
5. Evaluates a reference set of 28 drug–event pairs under US multidistrict litigation (`reference/litigated_reference_pairs.csv`).

## Folders

| Folder | Contents |
|---|---|
| `code/faers_surge.py` | Full pipeline (NumPy, pandas, SciPy, scikit-learn). `python faers_surge.py --new-quarters <dir> --rebuild` |
| `code/make_surge_fake.py` | Synthetic FAERS-shaped data with planted litigation and media surges, used to test the pipeline |
| `notebooks/` | Kaggle notebooks. Run 2 downloads the 2024–2025 FDA quarterly files itself; it needs Internet ON and takes about 1 hour on CPU |
| `reference/` | The 28 litigated reference pairs, with MDL numbers, drug names, Preferred Terms and sources |
| `results/tables/` | All result tables from the run (episodes, classifier performance, robustness, distortion, reference pairs) |
| `results/supplementary/` | Machine-readable copies of Supplementary Tables S2–S6 |
| `figures/` | Figures 1–5 |
| `manuscript/` | Manuscript, supplementary material and cover letter (Word) |

## Main results (run 2, 2004Q1–2025Q2)

- 18,679,776 deduplicated reports, of which 489,112 (2.62%) came from lawyers.
- 234,419 surge episodes in 168,104 pairs; 3,735 (1.6%) were litigation-driven.
- Gradient boosting: AUROC 0.965 and AUPRC 0.656 in grouped cross-validation; AUROC 0.993 and AUPRC 0.380 on the 2023–2025 test episodes.
- Removing lawyer reports removed 1.51% of 1,415,652 signals.

FAERS data are public and de-identified. Reports in FAERS do not establish that a drug caused an event, and nothing here bears on the merits of any litigation. The information in FAERS does not represent the opinion of the FDA.
