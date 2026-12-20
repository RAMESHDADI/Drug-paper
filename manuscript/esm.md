---
title: "Electronic Supplementary Material"
---

**How Much Do Analytic Choices Change Disproportionality Results in FAERS? A Multiverse Analysis with Empirical Calibration, Benchmarked on the OMOP Reference Set**

Dadi Ramesh, Madhu. Drug Safety (submitted)

# Table S1 MedDRA Preferred Terms defining the four OMOP outcomes

| Outcome | Preferred Terms |
|---|---|
| Acute liver injury | Drug-Induced Liver Injury; Hepatotoxicity; Liver Injury; Hepatitis Acute; Acute Hepatic Failure; Hepatic Failure; Hepatocellular Injury; Hepatitis Fulminant; Hepatitis Toxic; Jaundice Cholestatic; Mixed Liver Injury; Cholestatic Liver Injury |
| Acute kidney injury | Acute Kidney Injury; Renal Failure Acute; Renal Failure; Renal Injury; Nephropathy Toxic; Renal Tubular Necrosis; Acute Prerenal Failure |
| Acute myocardial infarction | Acute Myocardial Infarction; Myocardial Infarction |
| Upper gastrointestinal bleeding | Upper Gastrointestinal Haemorrhage; Gastrointestinal Haemorrhage; Gastric Ulcer Haemorrhage; Duodenal Ulcer Haemorrhage; Haematemesis; Melaena; Peptic Ulcer Haemorrhage; Gastric Haemorrhage |

All listed terms were present in the MedDRA version of the data set. Definitions were not Standardised MedDRA Queries.

# Table S2 Drug names and event definitions for the GLP-1 receptor agonist case study

| Item | Names or Preferred Terms |
|---|---|
| GLP-1 RA (exposure) | Semaglutide; Ozempic; Wegovy; Rybelsus; Liraglutide; Victoza; Saxenda; Xultophy; Dulaglutide; Trulicity; Exenatide; Byetta; Bydureon; Lixisenatide; Adlyxin; Lyxumia; Soliqua; Suliqua; Albiglutide; Tanzeum; Eperzan; Tirzepatide; Mounjaro; Zepbound |
| SGLT2i (comparator) | Empagliflozin; Jardiance; Synjardy; Glyxambi; Trijardy; Dapagliflozin; Farxiga; Forxiga; Xigduo; Qtern; Qternmet; Canagliflozin; Invokana; Invokamet; Ertugliflozin; Steglatro; Segluromet; Steglujan; Bexagliflozin; Brenzavvy; Sotagliflozin; Inpefa |
| Pancreatitis | Pancreatitis; Pancreatitis Acute; Pancreatitis Necrotising; Pancreatitis Haemorrhagic; Oedematous Pancreatitis |
| GI obstruction | Gastroparesis; Diabetic Gastroparesis; Gastrointestinal Hypomotility; Ileus; Ileus Paralytic; Mechanical Ileus; Intestinal Obstruction; Small Intestinal Obstruction; Obstruction Gastric; Impaired Gastric Emptying |
| Suicidality | Suicidal Ideation; Suicide Attempt; Completed Suicide; Suicidal Behaviour; Intentional Self-Injury |
| Optic neuropathy | Optic Ischaemic Neuropathy; Non-Arteritic Anterior Ischaemic Optic Neuropathy; Ischaemic Optic Neuropathy |
| Nausea/vomiting | Nausea; Vomiting |
| Gallbladder | Cholelithiasis; Cholecystitis; Cholecystitis Acute; Cholecystitis Chronic; Biliary Colic; Gallbladder Disorder |
| DKA | Diabetic Ketoacidosis; Euglycaemic Diabetic Ketoacidosis; Ketoacidosis |
| Genital mycotic | Genital Infection Fungal; Vulvovaginal Candidiasis; Vulvovaginal Mycotic Infection; Balanitis Candida; Genital Candidiasis |

Names were matched after normalisation (upper case, punctuation and parenthetical text removed) against all drug name fields. Terms absent from the data set's MedDRA version were ignored.

# Table S3 Negative-control outcomes for the case study

| Preferred Term | Present in data |
|---|---|
| Ingrowing Nail | Yes |
| Otitis Externa | Yes |
| Contact Dermatitis | No |
| Tooth Fracture | Yes |
| Ligament Sprain | Yes |
| Rotator Cuff Syndrome | Yes |
| Carpal Tunnel Syndrome | Yes |
| Plantar Fasciitis | Yes |
| Seasonal Allergy | Yes |
| Conjunctivitis Allergic | Yes |
| Tinea Pedis | Yes |
| Laceration | Yes |
| Sunburn | Yes |
| Hordeolum | Yes |
| Muscle Strain | Yes |
| Tendonitis | Yes |
| Bursitis | Yes |
| Dental Caries | Yes |
| Onychomycosis | Yes |
| Epicondylitis | Yes |

The authors selected these outcomes as common conditions with no known pharmacological link to either GLP-1 RAs or SGLT2is. The list was not adjudicated by an independent clinical panel (see Limitations in the main text).

# Table S4 READUS-PV checklist

| Reporting area | Where reported |
|---|---|
| Title and abstract: study type, database, drugs and events, main results | Title; Abstract |
| Background and rationale; objectives | Sections 1 and 2 |
| Data source, version and period covered | Section 3.1 |
| Data selection and handling of duplicates | Sections 3.1 and 3.3 (deduplication); Table 1 |
| Definition of drugs of interest, including drug-role selection and name matching | Sections 3.2, 3.3 and 3.7; ESM Table S2 |
| Definition of events (MedDRA terms) | Sections 3.2 and 3.7; ESM Tables S1 and S2 |
| Comparator / reference group | Sections 3.3 and 3.7; Table 1 |
| Disproportionality measure, statistical threshold and adjustment | Sections 3.3–3.5 |
| Handling of masking and other biases; negative and positive controls | Sections 3.3, 3.4 and 3.7; ESM Tables S3 and S7 |
| Sensitivity analyses | Section 3.3 (72/144 specifications); Section 3.6 |
| Software and code availability | Section 3.8; Declarations |
| Descriptive results: number of reports, cases and exposed cases | Section 4.1; Section 3.2 |
| Main disproportionality results with confidence intervals | Sections 4.2–4.5; Tables 2 and 3; Figs. 1–5 |
| Interpretation in light of limitations of spontaneous reporting; no causal claims | Sections 5.2–5.5 |
| Limitations | Section 5.5 |
| Funding, competing interests, data availability | Declarations |

This table maps the main READUS-PV reporting areas (Fusaroli et al., Drug Saf. 2024;47:575–84) to the manuscript. The completed official READUS-PV checklist is provided as a separate file at submission.

# Table S5 Performance of all 72 specifications on the OMOP reference set

| Dedup | Role | Reporter | Masked | Adjust | n | AUC | Sens raw | Spec raw | Sens cal | Spec cal | Type I raw | Type I cal | Null μ | Null σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| None | PS | All | No | MH | 265 | 0.870 | 0.654 | 0.939 | 0.278 | 0.985 | 0.553 | 0.045 | -0.81 | 1.11 |
| Case | PS | All | No | MH | 265 | 0.870 | 0.654 | 0.939 | 0.278 | 0.985 | 0.553 | 0.045 | -0.81 | 1.11 |
| Case | PS | All | No | Crude | 289 | 0.868 | 0.632 | 0.922 | 0.316 | 0.987 | 0.542 | 0.046 | -0.88 | 1.15 |
| None | PS | All | No | Crude | 289 | 0.868 | 0.632 | 0.922 | 0.316 | 0.987 | 0.542 | 0.046 | -0.88 | 1.15 |
| Two-stage | PS | All | No | MH | 265 | 0.868 | 0.654 | 0.939 | 0.278 | 0.985 | 0.538 | 0.045 | -0.80 | 1.12 |
| Two-stage | PS | All | No | Crude | 289 | 0.866 | 0.647 | 0.915 | 0.309 | 0.987 | 0.542 | 0.039 | -0.86 | 1.16 |
| None | PS | All | Yes | MH | 265 | 0.859 | 0.692 | 0.902 | 0.263 | 0.985 | 0.477 | 0.038 | -0.61 | 1.09 |
| Case | PS | All | Yes | MH | 265 | 0.859 | 0.692 | 0.902 | 0.263 | 0.985 | 0.477 | 0.038 | -0.61 | 1.09 |
| None | PS | All | Yes | Crude | 289 | 0.859 | 0.669 | 0.895 | 0.279 | 0.987 | 0.471 | 0.039 | -0.68 | 1.15 |
| Case | PS | All | Yes | Crude | 289 | 0.859 | 0.669 | 0.895 | 0.279 | 0.987 | 0.464 | 0.039 | -0.68 | 1.15 |
| Two-stage | PS | All | Yes | MH | 265 | 0.858 | 0.707 | 0.902 | 0.271 | 0.985 | 0.462 | 0.038 | -0.61 | 1.09 |
| Two-stage | PS | All | Yes | Crude | 289 | 0.857 | 0.676 | 0.895 | 0.279 | 0.987 | 0.464 | 0.039 | -0.68 | 1.15 |
| Two-stage | PS+SS | All | No | MH | 289 | 0.837 | 0.794 | 0.758 | 0.191 | 0.974 | 0.654 | 0.052 | -0.26 | 1.04 |
| None | PS+SS | All | No | MH | 289 | 0.836 | 0.794 | 0.771 | 0.184 | 0.974 | 0.641 | 0.046 | -0.27 | 1.04 |
| Case | PS+SS | All | No | MH | 289 | 0.836 | 0.794 | 0.771 | 0.184 | 0.974 | 0.641 | 0.046 | -0.27 | 1.04 |
| Two-stage | PS+SS+I | All | No | MH | 289 | 0.834 | 0.787 | 0.752 | 0.184 | 0.974 | 0.647 | 0.052 | -0.25 | 1.04 |
| Case | PS+SS+I | All | No | MH | 289 | 0.833 | 0.787 | 0.758 | 0.176 | 0.974 | 0.634 | 0.046 | -0.25 | 1.04 |
| None | PS+SS+I | All | No | MH | 289 | 0.833 | 0.787 | 0.758 | 0.176 | 0.974 | 0.634 | 0.046 | -0.25 | 1.04 |
| Case | PS | HCP | No | Crude | 289 | 0.833 | 0.632 | 0.928 | 0.331 | 0.967 | 0.353 | 0.046 | -0.56 | 0.90 |
| None | PS | HCP | No | Crude | 289 | 0.833 | 0.632 | 0.928 | 0.331 | 0.967 | 0.353 | 0.046 | -0.56 | 0.90 |
| Two-stage | PS | HCP | No | Crude | 289 | 0.829 | 0.632 | 0.922 | 0.331 | 0.967 | 0.366 | 0.039 | -0.55 | 0.90 |
| Case | PS | HCP | Yes | Crude | 289 | 0.829 | 0.654 | 0.902 | 0.324 | 0.967 | 0.340 | 0.046 | -0.43 | 0.88 |
| None | PS | HCP | Yes | Crude | 289 | 0.829 | 0.654 | 0.902 | 0.324 | 0.967 | 0.340 | 0.046 | -0.44 | 0.88 |
| Two-stage (default) | PS+SS | All | No | Crude | 289 | 0.827 | 0.772 | 0.752 | 0.221 | 0.974 | 0.706 | 0.052 | -0.26 | 1.09 |
| Case | PS+SS | All | No | Crude | 289 | 0.827 | 0.772 | 0.758 | 0.228 | 0.974 | 0.693 | 0.052 | -0.26 | 1.09 |
| None | PS+SS | All | No | Crude | 289 | 0.827 | 0.772 | 0.758 | 0.228 | 0.974 | 0.693 | 0.052 | -0.26 | 1.09 |
| Two-stage | PS | HCP | Yes | Crude | 289 | 0.826 | 0.654 | 0.902 | 0.324 | 0.967 | 0.327 | 0.046 | -0.43 | 0.88 |
| Two-stage | PS+SS+I | All | No | Crude | 289 | 0.825 | 0.772 | 0.745 | 0.206 | 0.974 | 0.693 | 0.052 | -0.24 | 1.09 |
| Case | PS+SS+I | All | No | Crude | 289 | 0.824 | 0.772 | 0.752 | 0.221 | 0.974 | 0.686 | 0.052 | -0.24 | 1.09 |
| None | PS+SS+I | All | No | Crude | 289 | 0.824 | 0.772 | 0.752 | 0.221 | 0.974 | 0.686 | 0.052 | -0.24 | 1.09 |
| Two-stage | PS+SS | All | Yes | MH | 289 | 0.823 | 0.787 | 0.706 | 0.176 | 0.967 | 0.608 | 0.059 | -0.09 | 1.01 |
| Case | PS+SS | All | Yes | MH | 289 | 0.821 | 0.787 | 0.706 | 0.184 | 0.967 | 0.608 | 0.059 | -0.09 | 1.01 |
| None | PS+SS | All | Yes | MH | 289 | 0.821 | 0.787 | 0.706 | 0.184 | 0.967 | 0.608 | 0.059 | -0.09 | 1.01 |
| Two-stage | PS+SS+I | All | Yes | MH | 289 | 0.820 | 0.787 | 0.686 | 0.184 | 0.967 | 0.621 | 0.059 | -0.07 | 1.01 |
| None | PS | HCP | No | MH | 244 | 0.819 | 0.659 | 0.911 | 0.288 | 0.964 | 0.455 | 0.045 | -0.46 | 0.90 |
| Case | PS | HCP | No | MH | 244 | 0.819 | 0.659 | 0.911 | 0.288 | 0.964 | 0.455 | 0.045 | -0.46 | 0.90 |
| Case | PS+SS+I | All | Yes | MH | 289 | 0.818 | 0.787 | 0.686 | 0.191 | 0.967 | 0.621 | 0.059 | -0.07 | 1.01 |
| None | PS+SS+I | All | Yes | MH | 289 | 0.818 | 0.787 | 0.686 | 0.191 | 0.967 | 0.621 | 0.059 | -0.07 | 1.01 |
| Two-stage | PS | HCP | No | MH | 244 | 0.817 | 0.674 | 0.893 | 0.295 | 0.964 | 0.464 | 0.045 | -0.46 | 0.91 |
| Two-stage | PS+SS | All | Yes | Crude | 289 | 0.815 | 0.787 | 0.725 | 0.191 | 0.974 | 0.614 | 0.052 | -0.09 | 1.06 |
| Case | PS | HCP | Yes | MH | 244 | 0.815 | 0.652 | 0.848 | 0.280 | 0.973 | 0.420 | 0.036 | -0.34 | 0.89 |
| None | PS | HCP | Yes | MH | 244 | 0.815 | 0.652 | 0.848 | 0.280 | 0.973 | 0.420 | 0.036 | -0.34 | 0.89 |
| None | PS+SS | All | Yes | Crude | 289 | 0.813 | 0.794 | 0.725 | 0.191 | 0.974 | 0.614 | 0.059 | -0.08 | 1.06 |
| Case | PS+SS | All | Yes | Crude | 289 | 0.813 | 0.794 | 0.725 | 0.191 | 0.974 | 0.614 | 0.059 | -0.08 | 1.06 |
| Two-stage | PS+SS+I | All | Yes | Crude | 289 | 0.813 | 0.787 | 0.706 | 0.191 | 0.967 | 0.627 | 0.059 | -0.07 | 1.07 |
| Two-stage | PS | HCP | Yes | MH | 244 | 0.813 | 0.667 | 0.839 | 0.273 | 0.973 | 0.429 | 0.036 | -0.34 | 0.89 |
| Case | PS+SS+I | All | Yes | Crude | 289 | 0.811 | 0.794 | 0.699 | 0.191 | 0.974 | 0.634 | 0.052 | -0.06 | 1.07 |
| None | PS+SS+I | All | Yes | Crude | 289 | 0.811 | 0.794 | 0.699 | 0.191 | 0.974 | 0.634 | 0.052 | -0.06 | 1.07 |
| Two-stage | PS+SS | HCP | No | Crude | 289 | 0.807 | 0.728 | 0.765 | 0.257 | 0.974 | 0.614 | 0.052 | -0.22 | 0.89 |
| Two-stage | PS+SS+I | HCP | No | Crude | 289 | 0.804 | 0.728 | 0.758 | 0.257 | 0.974 | 0.614 | 0.052 | -0.20 | 0.91 |
| Case | PS+SS | HCP | No | Crude | 289 | 0.804 | 0.721 | 0.784 | 0.250 | 0.974 | 0.595 | 0.052 | -0.22 | 0.89 |
| None | PS+SS | HCP | No | Crude | 289 | 0.804 | 0.721 | 0.784 | 0.250 | 0.974 | 0.595 | 0.052 | -0.22 | 0.89 |
| None | PS+SS+I | HCP | No | Crude | 289 | 0.802 | 0.721 | 0.765 | 0.250 | 0.974 | 0.621 | 0.052 | -0.20 | 0.90 |
| Case | PS+SS+I | HCP | No | Crude | 289 | 0.802 | 0.721 | 0.765 | 0.250 | 0.974 | 0.621 | 0.052 | -0.20 | 0.90 |
| Two-stage | PS+SS | HCP | No | MH | 284 | 0.801 | 0.735 | 0.750 | 0.206 | 0.973 | 0.615 | 0.061 | -0.16 | 0.88 |
| Case | PS+SS | HCP | No | MH | 285 | 0.800 | 0.735 | 0.758 | 0.199 | 0.973 | 0.604 | 0.060 | -0.17 | 0.88 |
| None | PS+SS | HCP | No | MH | 285 | 0.800 | 0.735 | 0.758 | 0.199 | 0.973 | 0.604 | 0.060 | -0.17 | 0.88 |
| Two-stage | PS+SS+I | HCP | No | MH | 284 | 0.800 | 0.750 | 0.736 | 0.199 | 0.973 | 0.628 | 0.061 | -0.15 | 0.89 |
| Case | PS+SS+I | HCP | No | MH | 285 | 0.798 | 0.743 | 0.738 | 0.191 | 0.973 | 0.624 | 0.060 | -0.15 | 0.89 |
| None | PS+SS+I | HCP | No | MH | 285 | 0.798 | 0.743 | 0.738 | 0.191 | 0.973 | 0.624 | 0.060 | -0.15 | 0.89 |
| Two-stage | PS+SS | HCP | Yes | Crude | 289 | 0.795 | 0.728 | 0.739 | 0.235 | 0.974 | 0.569 | 0.046 | -0.11 | 0.87 |
| Two-stage | PS+SS+I | HCP | Yes | Crude | 289 | 0.794 | 0.735 | 0.739 | 0.243 | 0.967 | 0.569 | 0.059 | -0.09 | 0.89 |
| Case | PS+SS | HCP | Yes | Crude | 289 | 0.793 | 0.728 | 0.739 | 0.235 | 0.974 | 0.556 | 0.052 | -0.11 | 0.87 |
| None | PS+SS | HCP | Yes | Crude | 289 | 0.793 | 0.728 | 0.739 | 0.235 | 0.974 | 0.556 | 0.052 | -0.11 | 0.87 |
| None | PS+SS+I | HCP | Yes | Crude | 289 | 0.790 | 0.735 | 0.732 | 0.213 | 0.967 | 0.575 | 0.059 | -0.09 | 0.89 |
| Case | PS+SS+I | HCP | Yes | Crude | 289 | 0.790 | 0.735 | 0.732 | 0.213 | 0.967 | 0.575 | 0.059 | -0.09 | 0.89 |
| Two-stage | PS+SS | HCP | Yes | MH | 283 | 0.789 | 0.719 | 0.723 | 0.185 | 0.966 | 0.588 | 0.054 | -0.06 | 0.86 |
| Two-stage | PS+SS+I | HCP | Yes | MH | 283 | 0.786 | 0.741 | 0.716 | 0.185 | 0.966 | 0.588 | 0.054 | -0.05 | 0.87 |
| Case | PS+SS | HCP | Yes | MH | 284 | 0.786 | 0.719 | 0.725 | 0.178 | 0.966 | 0.577 | 0.054 | -0.07 | 0.86 |
| None | PS+SS | HCP | Yes | MH | 284 | 0.786 | 0.719 | 0.725 | 0.178 | 0.966 | 0.577 | 0.054 | -0.07 | 0.87 |
| Case | PS+SS+I | HCP | Yes | MH | 284 | 0.784 | 0.741 | 0.718 | 0.185 | 0.966 | 0.591 | 0.054 | -0.05 | 0.88 |
| None | PS+SS+I | HCP | Yes | MH | 284 | 0.784 | 0.741 | 0.718 | 0.185 | 0.966 | 0.591 | 0.054 | -0.05 | 0.88 |

Sorted by AUC. AMI acute myocardial infarction, AUC area under the ROC curve of log ROR, cal. calibrated (leave-one-out for negative controls), Dedup deduplication, HCP healthcare professionals only, MH Mantel–Haenszel, n pairs with an estimate, Null μ and σ mean and standard deviation of the fitted empirical null (log scale), PS primary suspect, SS secondary suspect, I interacting, Sens sensitivity (p < 0.05 and ROR > 1 among 136 positive controls), Spec specificity, Type I share of 153 negative controls with p < 0.05. A machine-readable copy is provided as ESM_2_Table_S5_specification_performance.csv.

# Table S6 Multiverse summary for each of the 289 reference-set pairs

| Drug | Outcome | Control | Median ROR | IQR log ROR | Sig. ROR>1, uncal. (%) | Median cal. z | CRS (%) | Sig. ROR<1, cal. (%) | Flip |
|---|---|---|---|---|---|---|---|---|---|
| Citalopram | UGIB | Positive | 1.84 | 0.17 | 100 | 0.77 | 0 | 0 | No |
| Clindamycin | UGIB | Positive | 0.74 | 0.25 | 0 | -0.04 | 0 | 0 | No |
| Clopidogrel | UGIB | Positive | 18.56 | 0.45 | 100 | 3.32 | 100 | 0 | No |
| Diflunisal | UGIB | Positive | 2.37 | 1.02 | 0 | 0.87 | 0 | 0 | No |
| Escitalopram | UGIB | Positive | 1.62 | 0.18 | 100 | 0.84 | 0 | 0 | No |
| Etodolac | UGIB | Positive | 14.55 | 0.38 | 100 | 2.95 | 100 | 0 | No |
| Fluoxetine | UGIB | Positive | 1.15 | 0.30 | 51 | 0.39 | 0 | 0 | Yes |
| Flurbiprofen | UGIB | Positive | 3.07 | 0.52 | 71 | 1.35 | 0 | 0 | No |
| Ibuprofen | UGIB | Positive | 8.80 | 0.19 | 100 | 2.50 | 99 | 0 | No |
| Indomethacin | UGIB | Positive | 9.45 | 0.23 | 100 | 2.54 | 100 | 0 | No |
| Ketoprofen | UGIB | Positive | 5.63 | 0.23 | 100 | 2.00 | 53 | 0 | No |
| Ketorolac | UGIB | Positive | 4.03 | 0.22 | 100 | 1.72 | 17 | 0 | No |
| Meloxicam | UGIB | Positive | 7.46 | 0.22 | 100 | 2.33 | 93 | 0 | No |
| Nabumetone | UGIB | Positive | 3.10 | 0.26 | 89 | 1.47 | 0 | 0 | No |
| Naproxen | UGIB | Positive | 8.08 | 0.56 | 100 | 2.52 | 72 | 0 | No |
| Oxaprozin | UGIB | Positive | 2.75 | 0.43 | 71 | 1.26 | 0 | 0 | No |
| Piroxicam | UGIB | Positive | 7.79 | 0.26 | 100 | 2.32 | 100 | 0 | No |
| Potassium Chloride | UGIB | Positive | 1.35 | 0.42 | 62 | 0.56 | 0 | 0 | Yes |
| Sertraline | UGIB | Positive | 1.86 | 0.16 | 100 | 0.82 | 0 | 0 | No |
| Sulindac | UGIB | Positive | 10.41 | 0.55 | 100 | 2.57 | 100 | 0 | No |
| Tolmetin | UGIB | Positive | 4.38 | 0.25 | 50 | 1.41 | 0 | 0 | No |
| Valdecoxib | UGIB | Positive | 2.68 | 0.88 | 56 | 1.08 | 21 | 0 | No |
| Abacavir | UGIB | Negative | 0.67 | 0.39 | 0 | -0.15 | 0 | 0 | No |
| Acarbose | UGIB | Negative | 1.11 | 0.49 | 15 | 0.36 | 0 | 0 | No |
| Chlorambucil | UGIB | Negative | 0.45 | 0.58 | 0 | -0.48 | 0 | 0 | No |
| Cosyntropin | UGIB | Negative | 5.72 | 0.74 | 67 | 1.79 | 17 | 0 | No |
| Dacarbazine | UGIB | Negative | 0.60 | 0.47 | 0 | -0.23 | 0 | 0 | No |
| Darifenacin | UGIB | Negative | 3.22 | 0.62 | 58 | 1.38 | 8 | 0 | No |
| Dicyclomine | UGIB | Negative | 0.47 | 0.68 | 0 | -0.53 | 0 | 0 | No |
| Entecavir | UGIB | Negative | 1.29 | 0.31 | 42 | 0.54 | 0 | 0 | No |
| Epoetin Alfa | UGIB | Negative | 2.48 | 0.53 | 79 | 1.13 | 0 | 0 | No |
| Ferrous Gluconate | UGIB | Negative | 1.81 | 0.70 | 11 | 0.78 | 0 | 0 | No |
| Fluticasone | UGIB | Negative | 0.28 | 0.99 | 0 | -0.88 | 0 | 0 | No |
| Itraconazole | UGIB | Negative | 0.95 | 0.31 | 8 | 0.24 | 0 | 0 | No |
| Ketoconazole | UGIB | Negative | 0.28 | 0.49 | 0 | -1.00 | 0 | 0 | No |
| Lactulose | UGIB | Negative | 2.65 | 0.31 | 100 | 1.25 | 0 | 0 | No |
| Lamivudine | UGIB | Negative | 0.75 | 0.25 | 3 | 0.06 | 0 | 0 | Yes |
| Lipase | UGIB | Negative | 1.03 | 0.38 | 7 | 0.32 | 0 | 0 | Yes |
| Loratadine | UGIB | Negative | 0.18 | 0.96 | 0 | -1.48 | 0 | 0 | No |
| Mebendazole | UGIB | Negative | 1.99 | 0.48 | 21 | 0.95 | 0 | 0 | No |
| Methocarbamol | UGIB | Negative | 0.75 | 0.66 | 0 | -0.02 | 0 | 0 | No |
| Miconazole | UGIB | Negative | 1.36 | 1.57 | 50 | 0.65 | 8 | 0 | Yes |
| Nevirapine | UGIB | Negative | 0.52 | 0.31 | 0 | -0.40 | 0 | 0 | No |
| Nitrofurantoin | UGIB | Negative | 0.45 | 0.40 | 0 | -0.54 | 0 | 0 | No |
| Orlistat | UGIB | Negative | 0.24 | 1.11 | 0 | -0.95 | 0 | 0 | No |
| Oxybutynin | UGIB | Negative | 0.28 | 1.75 | 0 | -1.15 | 0 | 7 | No |
| Penicillin V | UGIB | Negative | 0.37 | 0.39 | 0 | -0.66 | 0 | 0 | No |
| Phentermine | UGIB | Negative | 0.66 | 0.81 | 0 | -0.13 | 0 | 0 | No |
| Pioglitazone | UGIB | Negative | 0.31 | 0.38 | 0 | -0.91 | 0 | 0 | No |
| Prochlorperazine | UGIB | Negative | 0.94 | 0.31 | 0 | 0.07 | 0 | 0 | No |
| Ramelteon | UGIB | Negative | 1.78 | 0.54 | 46 | 0.83 | 0 | 0 | No |
| Rosiglitazone | UGIB | Negative | 0.02 | 0.38 | 0 | -3.62 | 0 | 100 | No |
| Salmeterol | UGIB | Negative | 0.34 | 1.07 | 0 | -0.77 | 0 | 0 | No |
| Scopolamine | UGIB | Negative | 0.39 | 0.60 | 0 | -0.75 | 0 | 0 | No |
| Simethicone | UGIB | Negative | 2.04 | 0.49 | 22 | 0.86 | 0 | 0 | No |
| Sitagliptin | UGIB | Negative | 0.87 | 0.27 | 0 | 0.11 | 0 | 0 | No |
| Stavudine | UGIB | Negative | 0.86 | 0.26 | 0 | 0.06 | 0 | 0 | No |
| Sucralfate | UGIB | Negative | 3.18 | 0.33 | 100 | 1.41 | 0 | 0 | No |
| Temazepam | UGIB | Negative | 0.55 | 1.64 | 0 | -0.46 | 0 | 0 | No |
| Terbinafine | UGIB | Negative | 0.69 | 0.35 | 0 | -0.10 | 0 | 0 | No |
| Tetrahydrocannabinol | UGIB | Negative | 1.16 | 0.38 | 0 | 0.31 | 0 | 0 | No |
| Zidovudine | UGIB | Negative | 0.46 | 0.53 | 0 | -0.53 | 0 | 0 | No |
| Acyclovir | Kidney | Positive | 8.57 | 0.24 | 100 | 2.42 | 100 | 0 | No |
| Allopurinol | Kidney | Positive | 5.48 | 0.32 | 100 | 2.05 | 62 | 0 | No |
| Candesartan | Kidney | Positive | 7.43 | 0.23 | 100 | 2.34 | 100 | 0 | No |
| Capreomycin | Kidney | Positive | 4.07 | 1.65 | 100 | 1.48 | 33 | 0 | No |
| Captopril | Kidney | Positive | 4.66 | 0.23 | 100 | 1.83 | 22 | 0 | No |
| Chlorothiazide | Kidney | Positive | 7.11 | 0.48 | 85 | 2.04 | 67 | 0 | No |
| Cyclosporine | Kidney | Positive | 3.11 | 0.11 | 100 | 1.43 | 0 | 0 | No |
| Enalaprilat | Kidney | Positive | 6.04 | 0.27 | 67 | 1.90 | 31 | 0 | No |
| Etodolac | Kidney | Positive | 2.42 | 0.25 | 100 | 1.15 | 8 | 0 | No |
| Hydrochlorothiazide | Kidney | Positive | 5.52 | 0.36 | 100 | 1.98 | 61 | 0 | No |
| Ibuprofen | Kidney | Positive | 4.23 | 0.23 | 100 | 1.78 | 17 | 0 | No |
| Ketoprofen | Kidney | Positive | 6.28 | 0.24 | 100 | 2.16 | 100 | 0 | No |
| Ketorolac | Kidney | Positive | 2.83 | 0.17 | 100 | 1.33 | 0 | 0 | No |
| Lisinopril | Kidney | Positive | 3.89 | 0.26 | 100 | 1.63 | 17 | 0 | No |
| Meloxicam | Kidney | Positive | 2.23 | 0.14 | 100 | 1.06 | 0 | 0 | No |
| Naproxen | Kidney | Positive | 3.16 | 0.34 | 100 | 1.46 | 0 | 0 | No |
| Olmesartan Medoxomil | Kidney | Positive | 8.85 | 0.22 | 100 | 2.48 | 100 | 0 | No |
| Oxaprozin | Kidney | Positive | 0.39 | 1.11 | 0 | -0.40 | 0 | 0 | No |
| Piroxicam | Kidney | Positive | 1.63 | 0.29 | 71 | 0.81 | 0 | 0 | No |
| Telmisartan | Kidney | Positive | 4.27 | 0.21 | 100 | 1.74 | 18 | 0 | No |
| Acarbose | Kidney | Negative | 2.94 | 0.84 | 75 | 1.33 | 0 | 0 | No |
| Adenosine | Kidney | Negative | 0.51 | 0.43 | 0 | -0.26 | 0 | 0 | No |
| Benzocaine | Kidney | Negative | 0.30 | 0.27 | 0 | -0.85 | 0 | 0 | No |
| Benzonatate | Kidney | Negative | 1.82 | 1.01 | 67 | 0.71 | 0 | 0 | No |
| Chlorambucil | Kidney | Negative | 0.74 | 0.34 | 6 | -0.08 | 0 | 0 | Yes |
| Clozapine | Kidney | Negative | 0.50 | 0.21 | 0 | -0.41 | 0 | 0 | No |
| Dacarbazine | Kidney | Negative | 0.74 | 0.32 | 0 | 0.02 | 0 | 0 | No |
| Darbepoetin Alfa | Kidney | Negative | 0.64 | 0.22 | 0 | -0.17 | 0 | 0 | No |
| Darifenacin | Kidney | Negative | 2.01 | 0.57 | 61 | 0.84 | 0 | 0 | No |
| Darunavir | Kidney | Negative | 2.01 | 0.32 | 100 | 0.96 | 0 | 0 | No |
| Dicyclomine | Kidney | Negative | 3.55 | 0.99 | 67 | 1.38 | 0 | 0 | No |
| Disulfiram | Kidney | Negative | 0.87 | 0.44 | 0 | 0.19 | 0 | 0 | No |
| Eletriptan | Kidney | Negative | 0.24 | 0.44 | 0 | -1.18 | 0 | 0 | No |
| Entecavir | Kidney | Negative | 1.52 | 0.20 | 88 | 0.68 | 0 | 0 | No |
| Ergotamine | Kidney | Negative | 2.55 | 0.23 | 72 | 1.21 | 0 | 0 | No |
| Ferrous Gluconate | Kidney | Negative | 0.59 | 0.41 | 0 | -0.34 | 0 | 0 | No |
| Flutamide | Kidney | Negative | 0.97 | 0.56 | 17 | 0.14 | 0 | 0 | No |
| Gatifloxacin | Kidney | Negative | 1.17 | 0.54 | 21 | 0.47 | 0 | 0 | No |
| Griseofulvin | Kidney | Negative | 3.05 | 0.35 | 100 | 1.25 | 8 | 0 | No |
| Hyoscyamine | Kidney | Negative | 0.34 | 1.03 | 0 | -0.74 | 0 | 0 | No |
| Imipramine | Kidney | Negative | 0.78 | 0.59 | 0 | 0.25 | 0 | 0 | No |
| Infliximab | Kidney | Negative | 0.41 | 0.52 | 0 | -0.64 | 0 | 0 | No |
| Ketoconazole | Kidney | Negative | 1.16 | 0.56 | 42 | 0.48 | 0 | 0 | Yes |
| Lactulose | Kidney | Negative | 1.94 | 1.79 | 67 | 0.86 | 0 | 0 | Yes |
| Lipase | Kidney | Negative | 0.61 | 0.73 | 0 | -0.22 | 0 | 0 | No |
| Loratadine | Kidney | Negative | 0.19 | 1.48 | 0 | -1.44 | 0 | 44 | No |
| Metaxalone | Kidney | Negative | 1.21 | 0.39 | 25 | 0.40 | 0 | 0 | No |
| Methocarbamol | Kidney | Negative | 1.70 | 0.13 | 67 | 0.70 | 0 | 0 | No |
| Miconazole | Kidney | Negative | 0.18 | 1.40 | 0 | -1.40 | 0 | 11 | No |
| Nelfinavir | Kidney | Negative | 1.06 | 0.59 | 0 | 0.21 | 0 | 0 | No |
| Neostigmine | Kidney | Negative | 1.04 | 1.71 | 0 | 0.18 | 0 | 0 | No |
| Nortriptyline | Kidney | Negative | 0.41 | 0.15 | 0 | -0.69 | 0 | 0 | No |
| Orlistat | Kidney | Negative | 2.74 | 1.77 | 58 | 1.29 | 50 | 0 | Yes |
| Penicillin V | Kidney | Negative | 0.96 | 2.03 | 12 | 0.09 | 0 | 7 | Yes |
| Phentermine | Kidney | Negative | 1.06 | 0.72 | 25 | 0.34 | 0 | 0 | Yes |
| Primidone | Kidney | Negative | 0.17 | 0.72 | 0 | -1.12 | 0 | 0 | No |
| Prochlorperazine | Kidney | Negative | 0.42 | 0.51 | 0 | -0.52 | 0 | 0 | No |
| Ramelteon | Kidney | Negative | 0.30 | 0.34 | 0 | -0.89 | 0 | 0 | No |
| Rizatriptan | Kidney | Negative | 0.47 | 1.71 | 0 | -0.55 | 0 | 0 | No |
| Scopolamine | Kidney | Negative | 0.47 | 1.58 | 0 | -0.58 | 0 | 0 | No |
| Simethicone | Kidney | Negative | 0.69 | 1.03 | 0 | -0.18 | 0 | 0 | No |
| Sodium Phosphate, Monobasic | Kidney | Negative | 22.07 | 2.27 | 100 | 3.60 | 67 | 0 | No |
| Temazepam | Kidney | Negative | 0.34 | 0.71 | 0 | -0.90 | 0 | 0 | No |
| Tetrahydrocannabinol | Kidney | Negative | 0.43 | 0.37 | 0 | -0.57 | 0 | 0 | No |
| Thiothixene | Kidney | Negative | 0.96 | 0.14 | 0 | 0.12 | 0 | 0 | No |
| Tinidazole | Kidney | Negative | 0.99 | 0.19 | 0 | 0.12 | 0 | 0 | No |
| Urea | Kidney | Negative | 0.54 | 0.51 | 0 | -0.43 | 0 | 0 | No |
| Vitamin A | Kidney | Negative | 0.56 | 0.69 | 0 | -0.30 | 0 | 0 | No |
| Abacavir | Liver | Positive | 3.60 | 0.17 | 100 | 1.57 | 8 | 0 | No |
| Acetazolamide | Liver | Positive | 1.20 | 0.48 | 33 | 0.53 | 0 | 0 | No |
| Allopurinol | Liver | Positive | 5.40 | 0.38 | 100 | 1.95 | 44 | 0 | No |
| Bortezomib | Liver | Positive | 0.90 | 0.37 | 33 | 0.22 | 0 | 0 | Yes |
| Bosentan | Liver | Positive | 0.99 | 0.41 | 33 | 0.31 | 0 | 0 | Yes |
| Busulfan | Liver | Positive | 2.45 | 0.48 | 100 | 1.22 | 0 | 0 | No |
| Captopril | Liver | Positive | 1.87 | 0.50 | 67 | 0.85 | 0 | 0 | No |
| Carbamazepine | Liver | Positive | 3.48 | 0.28 | 100 | 1.56 | 0 | 0 | No |
| Caspofungin | Liver | Positive | 6.38 | 0.45 | 100 | 2.23 | 92 | 0 | No |
| Celecoxib | Liver | Positive | 2.56 | 1.04 | 83 | 1.04 | 0 | 0 | No |
| Ciprofloxacin | Liver | Positive | 3.13 | 0.25 | 100 | 1.42 | 0 | 0 | No |
| Clozapine | Liver | Positive | 0.37 | 0.44 | 0 | -0.73 | 0 | 0 | No |
| Cyclosporine | Liver | Positive | 1.74 | 0.44 | 100 | 0.89 | 0 | 0 | No |
| Dacarbazine | Liver | Positive | 1.98 | 0.44 | 75 | 1.01 | 0 | 0 | No |
| Darunavir | Liver | Positive | 2.38 | 0.39 | 100 | 1.21 | 0 | 0 | No |
| Didanosine | Liver | Positive | 5.11 | 0.53 | 100 | 1.98 | 56 | 0 | No |
| Diltiazem | Liver | Positive | 1.34 | 0.28 | 81 | 0.63 | 0 | 0 | No |
| Disulfiram | Liver | Positive | 11.22 | 0.59 | 100 | 2.66 | 100 | 0 | No |
| Efavirenz | Liver | Positive | 1.89 | 0.32 | 100 | 1.02 | 0 | 0 | No |
| Erythromycin | Liver | Positive | 2.62 | 0.45 | 100 | 1.26 | 0 | 0 | No |
| Etodolac | Liver | Positive | 2.16 | 0.57 | 67 | 0.87 | 0 | 0 | No |
| Fluconazole | Liver | Positive | 4.99 | 0.32 | 100 | 1.96 | 49 | 0 | No |
| Flutamide | Liver | Positive | 13.61 | 0.80 | 100 | 2.58 | 100 | 0 | No |
| Gemcitabine | Liver | Positive | 2.38 | 0.44 | 100 | 1.21 | 0 | 0 | No |
| Ibuprofen | Liver | Positive | 2.89 | 0.16 | 100 | 1.36 | 0 | 0 | No |
| Imatinib | Liver | Positive | 1.44 | 0.23 | 96 | 0.64 | 0 | 0 | No |
| Indomethacin | Liver | Positive | 1.70 | 0.57 | 67 | 0.88 | 0 | 0 | No |
| Infliximab | Liver | Positive | 1.17 | 0.90 | 50 | 0.35 | 0 | 0 | Yes |
| Interferon Beta-1A | Liver | Positive | 0.82 | 0.24 | 0 | 0.08 | 0 | 0 | No |
| Isoniazid | Liver | Positive | 24.98 | 0.44 | 100 | 3.60 | 100 | 0 | No |
| Itraconazole | Liver | Positive | 3.60 | 0.36 | 100 | 1.56 | 8 | 0 | No |
| Ketorolac | Liver | Positive | 1.15 | 0.98 | 33 | 0.30 | 0 | 0 | Yes |
| Lamivudine | Liver | Positive | 3.99 | 0.37 | 100 | 1.75 | 12 | 0 | No |
| Lamotrigine | Liver | Positive | 2.10 | 0.23 | 100 | 0.95 | 0 | 0 | No |
| Levofloxacin | Liver | Positive | 2.82 | 0.28 | 100 | 1.36 | 0 | 0 | No |
| Lisinopril | Liver | Positive | 0.67 | 0.26 | 0 | -0.17 | 0 | 0 | No |
| Methimazole | Liver | Positive | 9.61 | 0.30 | 100 | 2.52 | 100 | 0 | No |
| Methotrexate | Liver | Positive | 2.88 | 0.45 | 100 | 1.37 | 0 | 0 | No |
| Methyldopa | Liver | Positive | 3.74 | 1.59 | 100 | 1.39 | 33 | 0 | No |
| Naproxen | Liver | Positive | 2.06 | 0.45 | 83 | 1.08 | 0 | 0 | No |
| Nefazodone | Liver | Positive | 1.59 | 0.76 | 0 | 0.54 | 0 | 0 | No |
| Nevirapine | Liver | Positive | 4.40 | 0.71 | 100 | 1.76 | 22 | 0 | No |
| Niacin | Liver | Positive | 4.13 | 0.12 | 100 | 1.67 | 17 | 0 | No |
| Nifedipine | Liver | Positive | 1.24 | 0.66 | 50 | 0.45 | 0 | 0 | Yes |
| Nitrofurantoin | Liver | Positive | 8.32 | 0.33 | 100 | 2.45 | 100 | 0 | No |
| Norfloxacin | Liver | Positive | 5.32 | 1.47 | 100 | 1.79 | 33 | 0 | No |
| Nortriptyline | Liver | Positive | 0.22 | 0.74 | 0 | -1.10 | 0 | 0 | No |
| Ofloxacin | Liver | Positive | 3.74 | 0.58 | 100 | 1.55 | 0 | 0 | No |
| Orlistat | Liver | Positive | 4.06 | 1.39 | 100 | 1.78 | 50 | 0 | No |
| Oxaprozin | Liver | Positive | 4.94 | 0.28 | 100 | 1.76 | 33 | 0 | No |
| Penicillamine | Liver | Positive | 2.02 | 0.44 | 50 | 0.89 | 0 | 0 | No |
| Pioglitazone | Liver | Positive | 0.61 | 0.55 | 0 | -0.20 | 0 | 0 | No |
| Piroxicam | Liver | Positive | 3.45 | 0.48 | 100 | 1.48 | 0 | 0 | No |
| Posaconazole | Liver | Positive | 5.95 | 0.42 | 100 | 2.17 | 81 | 0 | No |
| Propylthiouracil | Liver | Positive | 13.87 | 0.42 | 100 | 2.86 | 100 | 0 | No |
| Quinapril | Liver | Positive | 0.50 | 0.37 | 0 | -0.47 | 0 | 0 | No |
| Ramipril | Liver | Positive | 2.26 | 0.51 | 94 | 1.11 | 0 | 0 | No |
| Rifampin | Liver | Positive | 13.80 | 0.51 | 100 | 3.02 | 100 | 0 | No |
| Stavudine | Liver | Positive | 3.74 | 0.49 | 100 | 1.69 | 10 | 0 | No |
| Sulindac | Liver | Positive | 1.03 | 1.24 | 1 | 0.17 | 0 | 0 | No |
| Tamoxifen | Liver | Positive | 1.86 | 0.51 | 81 | 0.90 | 0 | 0 | No |
| Tenofovir | Liver | Positive | 1.70 | 0.49 | 78 | 0.73 | 0 | 0 | Yes |
| Terbinafine | Liver | Positive | 5.22 | 0.14 | 100 | 1.97 | 54 | 0 | No |
| Thioguanine | Liver | Positive | 4.61 | 0.75 | 92 | 1.76 | 25 | 0 | No |
| Tipranavir | Liver | Positive | 37.85 | 0.98 | 100 | 3.63 | 100 | 0 | No |
| Trandolapril | Liver | Positive | 2.38 | 0.77 | 67 | 1.06 | 0 | 0 | No |
| Valproate | Liver | Positive | 3.16 | 0.43 | 100 | 1.38 | 4 | 0 | No |
| Voriconazole | Liver | Positive | 6.71 | 0.29 | 100 | 2.27 | 100 | 0 | No |
| Zalcitabine | Liver | Positive | 2.31 | 2.15 | 33 | 0.83 | 33 | 0 | No |
| Zidovudine | Liver | Positive | 2.55 | 0.48 | 100 | 1.24 | 0 | 0 | No |
| Adenosine | Liver | Negative | 1.59 | 1.12 | 36 | 0.64 | 0 | 0 | No |
| Benzocaine | Liver | Negative | 0.90 | 0.73 | 0 | 0.11 | 0 | 0 | No |
| Benzonatate | Liver | Negative | 2.36 | 0.61 | 67 | 1.04 | 0 | 0 | No |
| Dicyclomine | Liver | Negative | 2.86 | 0.18 | 67 | 1.23 | 0 | 0 | No |
| Droperidol | Liver | Negative | 1.34 | 0.64 | 22 | 0.44 | 0 | 0 | No |
| Ferrous Gluconate | Liver | Negative | 2.22 | 0.22 | 53 | 0.93 | 0 | 0 | No |
| Flavoxate | Liver | Negative | 17.46 | 0.87 | 100 | 2.44 | 100 | 0 | No |
| Fluticasone | Liver | Negative | 0.25 | 1.11 | 0 | -1.18 | 0 | 0 | No |
| Gatifloxacin | Liver | Negative | 0.96 | 0.39 | 0 | 0.17 | 0 | 0 | No |
| Hyoscyamine | Liver | Negative | 0.52 | 0.08 | 0 | -0.38 | 0 | 0 | No |
| Ketotifen | Liver | Negative | 0.92 | 1.76 | 17 | 0.11 | 0 | 0 | Yes |
| Lactulose | Liver | Negative | 1.75 | 1.20 | 67 | 0.78 | 0 | 0 | No |
| Lipase | Liver | Negative | 0.71 | 0.92 | 0 | -0.15 | 0 | 0 | No |
| Miconazole | Liver | Negative | 0.17 | 1.24 | 0 | -1.25 | 0 | 0 | No |
| Neostigmine | Liver | Negative | 1.55 | 0.83 | 33 | 0.63 | 0 | 0 | No |
| Oxybutynin | Liver | Negative | 0.53 | 0.68 | 0 | -0.37 | 0 | 0 | No |
| Paromomycin | Liver | Negative | 12.13 | 1.03 | 67 | 2.61 | 67 | 0 | No |
| Penicillin V | Liver | Negative | 2.31 | 0.72 | 67 | 1.10 | 0 | 0 | No |
| Phentermine | Liver | Negative | 0.90 | 0.65 | 0 | 0.23 | 0 | 0 | No |
| Primidone | Liver | Negative | 0.99 | 1.01 | 25 | 0.26 | 0 | 0 | No |
| Salmeterol | Liver | Negative | 0.34 | 0.72 | 0 | -0.79 | 0 | 0 | No |
| Scopolamine | Liver | Negative | 0.80 | 1.73 | 0 | -0.06 | 0 | 0 | No |
| Sitagliptin | Liver | Negative | 1.54 | 0.26 | 83 | 0.70 | 0 | 0 | No |
| Sucralfate | Liver | Negative | 1.09 | 0.56 | 31 | 0.37 | 0 | 0 | No |
| Tetrahydrocannabinol | Liver | Negative | 0.78 | 0.36 | 0 | -0.08 | 0 | 0 | No |
| Tinidazole | Liver | Negative | 2.50 | 0.60 | 32 | 0.96 | 0 | 0 | No |
| Almotriptan | AMI | Positive | 2.23 | 0.62 | 51 | 0.99 | 8 | 0 | No |
| Amlodipine | AMI | Positive | 1.01 | 0.25 | 33 | 0.26 | 0 | 0 | Yes |
| Bromocriptine | AMI | Positive | 1.44 | 0.39 | 21 | 0.56 | 0 | 0 | No |
| Darbepoetin Alfa | AMI | Positive | 0.86 | 0.26 | 8 | 0.07 | 0 | 0 | Yes |
| Dipyridamole | AMI | Positive | 1.51 | 0.43 | 50 | 0.57 | 0 | 0 | No |
| Eletriptan | AMI | Positive | 1.39 | 0.54 | 25 | 0.54 | 0 | 0 | No |
| Epoetin Alfa | AMI | Positive | 2.92 | 0.32 | 100 | 1.49 | 12 | 0 | No |
| Estradiol | AMI | Positive | 0.83 | 0.61 | 25 | 0.09 | 0 | 0 | Yes |
| Estrogens, Conjugated (Usp) | AMI | Positive | 0.91 | 0.31 | 0 | 0.23 | 0 | 0 | No |
| Etodolac | AMI | Positive | 0.57 | 0.87 | 0 | -0.33 | 0 | 0 | No |
| Factor Viia | AMI | Positive | 2.79 | 0.25 | 100 | 1.26 | 0 | 0 | No |
| Imipramine | AMI | Positive | 0.25 | 0.44 | 0 | -0.95 | 0 | 0 | No |
| Indomethacin | AMI | Positive | 2.60 | 1.09 | 67 | 1.19 | 0 | 0 | No |
| Ketoprofen | AMI | Positive | 0.36 | 1.24 | 0 | -0.89 | 0 | 0 | No |
| Ketorolac | AMI | Positive | 0.30 | 0.26 | 0 | -0.95 | 0 | 0 | No |
| Nabumetone | AMI | Positive | 1.01 | 0.31 | 0 | 0.22 | 0 | 0 | No |
| Naratriptan | AMI | Positive | 0.75 | 0.51 | 0 | -0.03 | 0 | 0 | No |
| Nifedipine | AMI | Positive | 0.64 | 0.50 | 0 | -0.19 | 0 | 0 | No |
| Nortriptyline | AMI | Positive | 0.90 | 0.29 | 0 | 0.18 | 0 | 0 | No |
| Oxaprozin | AMI | Positive | 3.07 | 0.51 | 67 | 1.12 | 0 | 0 | No |
| Piroxicam | AMI | Positive | 1.32 | 0.25 | 14 | 0.50 | 0 | 0 | No |
| Rizatriptan | AMI | Positive | 2.01 | 0.54 | 75 | 0.92 | 0 | 0 | No |
| Sumatriptan | AMI | Positive | 1.59 | 0.55 | 79 | 0.77 | 0 | 0 | Yes |
| Zolmitriptan | AMI | Positive | 2.36 | 0.45 | 79 | 1.10 | 3 | 0 | No |
| Acarbose | AMI | Negative | 0.24 | 0.27 | 0 | -1.05 | 0 | 0 | No |
| Acetazolamide | AMI | Negative | 0.65 | 1.81 | 0 | -0.29 | 0 | 0 | No |
| Chlorambucil | AMI | Negative | 0.64 | 0.36 | 0 | -0.16 | 0 | 0 | No |
| Clindamycin | AMI | Negative | 0.24 | 0.17 | 0 | -1.20 | 0 | 0 | No |
| Dicyclomine | AMI | Negative | 0.23 | 1.00 | 0 | -0.55 | 0 | 0 | No |
| Didanosine | AMI | Negative | 1.54 | 1.27 | 58 | 0.56 | 0 | 0 | Yes |
| Entecavir | AMI | Negative | 0.49 | 0.24 | 0 | -0.55 | 0 | 0 | No |
| Ferrous Gluconate | AMI | Negative | 26.03 | 0.49 | 67 | 3.65 | 67 | 0 | No |
| Flutamide | AMI | Negative | 0.90 | 0.48 | 0 | 0.13 | 0 | 0 | No |
| Fluticasone | AMI | Negative | 1.16 | 0.54 | 54 | 0.53 | 0 | 0 | Yes |
| Gatifloxacin | AMI | Negative | 0.17 | 0.95 | 0 | -1.13 | 0 | 0 | No |
| Hyoscyamine | AMI | Negative | 0.81 | 0.50 | 0 | 0.10 | 0 | 0 | No |
| Ketoconazole | AMI | Negative | 0.16 | 1.01 | 0 | -1.39 | 0 | 0 | No |
| Lactulose | AMI | Negative | 1.57 | 1.70 | 61 | 0.57 | 0 | 0 | Yes |
| Lipase | AMI | Negative | 0.60 | 0.46 | 0 | -0.22 | 0 | 0 | No |
| Lithium Citrate | AMI | Negative | 3.84 | 0.99 | 50 | 1.42 | 1 | 0 | No |
| Loratadine | AMI | Negative | 0.06 | 1.02 | 0 | -2.33 | 0 | 75 | No |
| Metaxalone | AMI | Negative | 0.28 | 0.47 | 0 | -0.86 | 0 | 0 | No |
| Methimazole | AMI | Negative | 0.16 | 0.50 | 0 | -1.31 | 0 | 0 | No |
| Methocarbamol | AMI | Negative | 0.36 | 0.92 | 0 | -0.77 | 0 | 0 | No |
| Nelfinavir | AMI | Negative | 2.15 | 1.61 | 67 | 0.91 | 0 | 0 | No |
| Nevirapine | AMI | Negative | 0.80 | 0.38 | 0 | 0.08 | 0 | 0 | No |
| Oxybutynin | AMI | Negative | 0.08 | 0.65 | 0 | -2.02 | 0 | 65 | No |
| Penicillin V | AMI | Negative | 0.27 | 1.43 | 0 | -1.13 | 0 | 0 | No |
| Posaconazole | AMI | Negative | 0.41 | 0.21 | 0 | -0.68 | 0 | 0 | No |
| Primidone | AMI | Negative | 0.25 | 0.35 | 0 | -1.06 | 0 | 0 | No |
| Prochlorperazine | AMI | Negative | 0.64 | 0.86 | 11 | -0.17 | 0 | 0 | Yes |
| Salmeterol | AMI | Negative | 1.24 | 0.27 | 65 | 0.57 | 0 | 0 | Yes |
| Scopolamine | AMI | Negative | 1.13 | 0.71 | 17 | 0.21 | 0 | 0 | Yes |
| Simethicone | AMI | Negative | 0.90 | 0.49 | 0 | 0.09 | 0 | 0 | No |
| Sitagliptin | AMI | Negative | 1.47 | 0.30 | 75 | 0.65 | 0 | 0 | No |
| Sodium Phosphate, Monobasic | AMI | Negative | 1.17 | 0.33 | 0 | 0.40 | 0 | 0 | No |
| Stavudine | AMI | Negative | 1.33 | 0.71 | 56 | 0.45 | 0 | 0 | No |
| Sucralfate | AMI | Negative | 0.16 | 0.74 | 0 | -1.19 | 0 | 0 | No |
| Sulfasalazine | AMI | Negative | 1.15 | 1.50 | 50 | 0.29 | 0 | 0 | Yes |
| Temazepam | AMI | Negative | 0.09 | 0.92 | 0 | -1.67 | 0 | 33 | No |
| Terbinafine | AMI | Negative | 0.19 | 0.46 | 0 | -1.33 | 0 | 8 | No |
| Tetrahydrocannabinol | AMI | Negative | 0.84 | 0.46 | 0 | 0.10 | 0 | 0 | No |
| Tipranavir | AMI | Negative | 0.97 | 0.59 | 0 | 0.16 | 0 | 0 | No |

Each pair was analysed under 72 specifications. AMI acute myocardial infarction, UGIB upper gastrointestinal bleeding, Liver acute liver injury, Kidney acute kidney injury. Median ROR: median over specifications. IQR log ROR: interquartile range of log ROR. Sig. ROR>1, uncal.: share of specifications with uncalibrated p < 0.05 and ROR > 1. CRS: calibrated robustness score, share with calibrated p < 0.05 and ROR > 1. Sig. ROR<1, cal.: share with calibrated p < 0.05 and ROR < 1. Flip: significant (uncalibrated) in opposite directions in different specifications. A machine-readable copy is provided as ESM_3_Table_S6_pair_summaries.csv.

# Table S7 Masking ingredients removed in the masked specifications

| Outcome | Ingredients removed (most frequent set; pairs using it) |
|---|---|
| Acute liver injury | Calcium Glubionate; Flumethasone Pivalate; Pyrazinamide; Paracetamol; Isoniazid (115 of 116 pairs) |
| Acute kidney injury | Trasylol; Emtricitabine Rilpivirine Hydrochloride Tenofovir Disoproxil Fumarate; Omeprazole Magnesium; Dexlansoprazole; Cobicistat Elvitegravir Emtricitabine Tenofovir Disoproxil Fumarate (86 of 86 pairs) |
| Acute myocardial infarction | Propacet 100; Propoxyphene Napsylate W Acetaminophen; Propoxyphene Hcl; Vioxx; Rosiglitazone Maleate (100 of 100 pairs) |
| Upper gastrointestinal bleeding | Rivaroxaban; Aspirin; Dabigatran; Clopidogrel Bisulfate; Pradaxa (88 of 89 pairs) |

For each outcome, suspect-role ingredients with at least 20 outcome reports were ranked by reporting odds ratio; the five highest-ranked, excluding the target drug, were removed. When a target drug was among the top five, the next-ranked ingredient was used, so the set differed for a few pairs. Brand names were not always merged with their ingredients.