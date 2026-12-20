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

# Table S5 Performance of all 72 specifications

Provided as a separate file: reference_spec_performance.csv (one row per specification: AUC, sensitivity, specificity and type I error before and after calibration, and the fitted null mean and standard deviation).

# Table S6 Per-pair multiverse summaries

Provided as a separate file: reference_pair_summary.csv (one row per reference-set pair: median and interquartile range of log ROR, share of significant specifications, calibrated robustness score, direction flip).

# Table S7 Masking ingredients removed in the masked specifications

| Outcome | Ingredients removed (most frequent set; pairs using it) |
|---|---|
| Acute liver injury | Calcium Glubionate; Flumethasone Pivalate; Pyrazinamide; Paracetamol; Isoniazid (115 of 116 pairs) |
| Acute kidney injury | Trasylol; Emtricitabine Rilpivirine Hydrochloride Tenofovir Disoproxil Fumarate; Omeprazole Magnesium; Dexlansoprazole; Cobicistat Elvitegravir Emtricitabine Tenofovir Disoproxil Fumarate (86 of 86 pairs) |
| Acute myocardial infarction | Propacet 100; Propoxyphene Napsylate W Acetaminophen; Propoxyphene Hcl; Vioxx; Rosiglitazone Maleate (100 of 100 pairs) |
| Upper gastrointestinal bleeding | Rivaroxaban; Aspirin; Dabigatran; Clopidogrel Bisulfate; Pradaxa (88 of 89 pairs) |

For each outcome, suspect-role ingredients with at least 20 outcome reports were ranked by reporting odds ratio; the five highest-ranked, excluding the target drug, were removed. When a target drug was among the top five, the next-ranked ingredient was used, so the set differed for a few pairs. Brand names were not always merged with their ingredients.