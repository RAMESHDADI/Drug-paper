# MV-CAL results (auto-generated; numbers from this run)

## Benchmark on the reference set
- Pairs analysed: 289 (136 positive, 153 negative); specifications: 72
- AUC across single specifications: 0.784 to 0.870 (median 0.819)
- Default specification AUC: 0.827 (95% CI 0.777-0.870)
- Calibrated robustness score (CRS) AUC: 0.677 (0.633-0.723)
- Median calibrated z AUC: 0.829 (0.776-0.875)
- Uncalibrated multiverse share AUC: 0.838 (0.791-0.881)
- Type I error on negative controls, uncalibrated: median 59.3% (range 32.7%-70.6%)
- Type I error, calibrated (leave-one-out): median 5.2% (range 3.6%-6.1%)
- Default spec sensitivity/specificity: uncalibrated 0.77/0.75; calibrated 0.22/0.97
- Pairs with significant results in BOTH directions across specifications: 10.0%
- Mean share of variance by analytic choice: role 42.0%, reporter 29.0%, adjust 11.7%, masking 9.4%, interactions 8.2%, dedup 0.6%

## GLP-1 case study
- Negative-control outcomes found: 19
- Mean share of variance by analytic choice: reference 66.2%, reporter 27.6%, interactions 4.4%, adjust 1.0%, role 0.8%, masking 0.2%, dedup 0.0%

| Event | median ROR | CRS (harmful) | CRS (protective) | direction flips (uncalibrated) |
|---|---|---|---|---|
| DKA | 0.28 | 50% | 50% | True |
| GI obstruction | 3.58 | 100% | 0% | False |
| Gallbladder | 5.09 | 100% | 0% | False |
| Genital mycotic | 0.11 | 0% | 58% | False |
| Nausea/vomiting | 3.91 | 92% | 0% | False |
| Optic neuropathy | 1.53 | 0% | 0% | False |
| Pancreatitis | 9.48 | 100% | 0% | False |
| Suicidality | 0.57 | 8% | 19% | True |

Runtime: 37.4 min
