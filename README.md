# How much do analytic choices change disproportionality results in FAERS?

Code, results, figures and manuscript files for:

> Dadi Ramesh, Madhu. *How Much Do Analytic Choices Change Disproportionality Results in FAERS? A Multiverse Analysis with Empirical Calibration, Benchmarked on the OMOP Reference Set.* Manuscript prepared for *Drug Safety*.

The study (MV-CAL) runs every combination of five common analytic choices for FAERS disproportionality analysis (72 specifications), calibrates each specification against negative controls, and scores them on the OMOP reference set (289 drug–outcome pairs). A GLP-1 receptor agonist case study adds an SGLT2 inhibitor active comparator (144 specifications).

## Main results

| Result | Value |
|---|---|
| AUC across 72 specifications | 0.784–0.870 (default 0.827) |
| Variance in log ROR explained by drug role / reporter / deduplication | 42.0% / 29.0% / 0.6% |
| Negative controls with p < 0.05, uncalibrated → calibrated (median) | 59.3% → 5.2% |
| Sensitivity, uncalibrated → calibrated (median) | 0.732 → 0.224 |
| Pairs significant in opposite directions across specifications | 29 of 289 (10.0%) |
| Calibrated robustness score AUC vs default | 0.677 vs 0.827 (hypothesis not supported) |
| GLP-1 case: variance explained by reference group | 66.2% |

## Repository layout

```
code/
  multiverse/faers_multiverse.py          MV-CAL pipeline (cache build, multiverse, calibration, benchmark, case study)
  multiverse/FAERS_multiverse_kaggle.ipynb Kaggle notebook that writes and runs the pipeline
  paper/make_figures.py                   redraws the 5 manuscript figures from results/
  paper/paper_stats.py                    recomputes Table 2 and the paired-bootstrap AUC differences
  conference_glp1/faers_glp1_paper.py     earlier conference-paper pipeline (GLP-1 RA vs SGLT2i scenarios)
results/
  results.json, results_summary.md, run_log.txt   outputs of the Kaggle run (37.4 min, CPU)
  omop_reference_set.csv                           OMOP reference set as used
  tables/                                          per-specification, per-pair and case-study tables
figures/                                  Fig. 1–5 at 84 mm / 174 mm width, 400 dpi
manuscript/                               Word manuscript and supplementary material (+ Markdown sources)
```

## How to reproduce

1. **Data.** The study used the Kaggle dataset [FAERS Parsed](https://www.kaggle.com/datasets/rangan25102/faers-parsed) (legacy AERS + FAERS, 2004–2023). Add it, or another parsed FAERS/AERS dataset (DEMOGRAPHIC, DRUG, REACTION, OUTCOME, INDICATION, SOURCE, THERAPY as CSV, or a SQLite file) to a Kaggle notebook. FAERS raw data are public from the US FDA; they are not included here.
2. **Run the pipeline** (about 40 minutes on a Kaggle CPU notebook):
   ```bash
   python code/multiverse/faers_multiverse.py --base /kaggle/input/<your-dataset> \
       --out /kaggle/working/mv_results --cache /kaggle/working/mv_cache
   ```
   The OMOP reference set is downloaded from the OHDSI MethodEvaluation package (needs `pyreadr`), or pass a CSV with `--reference`.
   Or import `code/multiverse/FAERS_multiverse_kaggle.ipynb` into Kaggle and run all cells.
3. **Figures and manuscript numbers** from the results folder:
   ```bash
   pip install -r requirements.txt
   python code/paper/make_figures.py
   python code/paper/paper_stats.py
   ```

## Notes and limitations

- The GLP-1 negative-control outcomes (`GLP1_NEGATIVE_CONTROL_PTS` in the pipeline) are candidates and still need clinical review.
- Outcomes are defined by MedDRA Preferred Term lists, not SMQs.
- The masking step groups name variants of an ingredient, but some brand names are not merged with their ingredients.
- Disproportionality estimates come from spontaneous reports and do not measure incidence or causation.

## Contact

Dr Dadi Ramesh, School of Computer Science and Artificial Intelligence, SR University, Warangal, Telangana 506371, India — d.ramesh@sru.edu.in — ORCID 0000-0002-3967-8914
