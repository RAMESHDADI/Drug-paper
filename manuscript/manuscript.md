---
title: "How Much Do Analytic Choices Change Disproportionality Results in FAERS? A Multiverse Analysis with Empirical Calibration, Benchmarked on the OMOP Reference Set"
---

**Running title:** Multiverse disproportionality analysis in FAERS

Dadi Ramesh^1^\*, Madhu^2^

^1^ School of Computer Science and Artificial Intelligence, SR University, Warangal, Telangana 506371, India

^2^ Department of Computer Science and Engineering, Malla Reddy (MR) Deemed to be University, Hyderabad, Telangana 500100, India

\* Corresponding author

**Corresponding author:** Dr Dadi Ramesh, School of Computer Science and Artificial Intelligence, SR University, Warangal, Telangana 506371, India. Email: d.ramesh@sru.edu.in

**ORCID:** Dadi Ramesh 0000-0002-3967-8914; Madhu 0000-0002-5494-3376 (email: madhu0525@gmail.com)

**Word count:** abstract 246; main text 4,311 (Introduction to Conclusions). Tables 3; figures 5; electronic supplementary material 1.

**Keywords:** pharmacovigilance; FAERS; disproportionality analysis; multiverse analysis; empirical calibration; negative controls; GLP-1 receptor agonists

# Abstract

**Introduction:** Disproportionality analyses of the US FDA Adverse Event Reporting System (FAERS) require many analytic choices, but published studies usually report one specification.

**Objective:** To measure how much these choices change results, and whether empirical calibration or a multiverse summary makes them more reliable.

**Methods:** We analysed 17,035,558 legacy AERS and FAERS reports. For 289 OMOP reference-set pairs (136 positive, 153 negative controls), we computed reporting odds ratios under 72 specifications crossing deduplication, drug role, reporter type, masking and stratified adjustment. Each specification was calibrated with an empirical null fitted to the negative controls, scored leave-one-out. A case study of glucagon-like peptide-1 receptor agonists added a sodium–glucose cotransporter-2 inhibitor comparator (144 specifications, 19 negative-control outcomes).

**Results:** The area under the ROC curve (AUC) ranged from 0.784 to 0.870 across specifications. Drug role and reporter type explained 42.0% and 29.0% of variance in log reporting odds ratios; deduplication explained 0.6%. Uncalibrated, a median 59.3% of negative controls reached p < 0.05; after calibration, 5.2%, but sensitivity fell from 0.732 to 0.224. Ten percent of pairs gave significant results in opposite directions. A pre-specified robustness score, the share of specifications with a calibrated signal, discriminated worse than the default specification (AUC 0.677 vs 0.827). In the case study, the reference group explained 66.2% of variance; suicidality and diabetic ketoacidosis changed direction with it.

**Conclusion:** Single-specification FAERS results are fragile. Calibration controls false positives at a large cost in sensitivity. Studies should report the specification range and calibrate against negative controls.

# Key Points

- Across 72 defensible ways of analysing the same FAERS data, drug-role definition and reporter type changed reporting odds ratios far more than deduplication, and one pair in ten gave significant results in opposite directions.
- Without calibration, more than half of negative-control pairs were statistically significant; empirical calibration restored a false-positive rate near 5% but detected only about one in four positive controls.
- Counting how many specifications give a calibrated signal did not identify true associations better than a single default analysis; reporting the full specification range and a calibrated estimate is a better use of the multiverse.

# 1 Introduction

Disproportionality analysis of spontaneous reports is the main quantitative tool for signal detection in pharmacovigilance. It compares how often an event is reported with a drug against how often it is reported with all other drugs. Its limits are well known: reporting is selective, the denominator is unknown, and a disproportionality estimate is not a measure of risk [1].

Publications of disproportionality analyses based on the US Food and Drug Administration Adverse Event Reporting System (FAERS) have grown quickly in number, and concern about their quality has grown with them [2]. Each of these analyses rests on many choices that are individually defensible: how to remove duplicate reports, which drug roles count as exposure, which reporters to include, whether to remove drugs that mask the signal, whether to stratify, and what to compare against. A published study usually reports one combination of these choices, so readers cannot tell how much the result depends on it. In addition, p-values from FAERS are rarely checked against drug–event pairs known to have no causal relation, so their false-positive rate is unknown.

Here we (i) quantify how much each analytic choice changes reporting odds ratios (RORs) in FAERS, using the Observational Medical Outcomes Partnership (OMOP) reference set of known positive and negative controls [3]; (ii) measure the false-positive rate on negative controls before and after per-specification empirical calibration; (iii) test a pre-specified summary of the multiverse of specifications, the calibrated robustness score; and (iv) illustrate the approach in glucagon-like peptide-1 receptor agonists (GLP-1 RAs), where several safety questions remain contested.

# 2 Related Work

## 2.1 Disproportionality measures and their evaluation

Frequentist measures of disproportionality include the proportional reporting ratio and the ROR [4, 5]; Bayesian shrinkage measures include the information component [6, 7]. These measures rank drug–event pairs similarly when counts are large and differ mainly for sparse data [5]. Their main weaknesses lie in the data rather than in the statistic: under-reporting, stimulated reporting, confounding by indication and the absence of a denominator [1].

Two lines of work evaluate these methods empirically. Harpaz et al. compared signal-detection algorithms on FAERS against a reference standard of known adverse drug reactions [8]. Ryan et al. built the OMOP reference set of 399 positive and negative drug–outcome pairs to support methodological research in drug safety [3]. Both kept the data preparation fixed and varied the algorithm. The present study does the reverse: it keeps the statistic fixed and varies the analytic choices around it.

## 2.2 Analytic choices in FAERS analyses

Several of the choices we study have been examined one at a time. Duplicate reports can be extreme in FAERS [9], and probabilistic record linkage using structured and narrative fields can identify many of them [10]. The FDA now applies a pipeline of this kind to the whole database, and it marked about 5 million of 29 million reports as duplicates [11]. When four deduplication strategies were compared on control pairs, the proportional reporting ratio of a single pair moved by up to about half, and the direction of the change differed between pairs [12]. Masking, in which drugs strongly associated with an event hide the signal of other drugs, has been measured in two spontaneous-reporting databases [13]. Drug role and reference group can decide whether a signal exists at all: for ranitidine and cancer, strong signals in the whole of FAERS weakened or vanished against an active comparator and after a time restriction, and in a Japanese database a signal among suspect-drug reports disappeared when all drug roles were counted [14]. Reporter type matters too: in a comparison of tirzepatide and semaglutide, the share of reports from healthcare professionals differed several-fold between the two drugs, and some signals appeared only in the healthcare-professional subset [15]. Whether disproportionality can compare the safety profiles of two drugs, and what comparator to use, have been examined both empirically and in a methodological review [16, 17].

Concern about the overall quality of FAERS studies has also grown. The READUS-PV guideline sets out what a disproportionality study should report [18], and commentators have argued that reporting alone is not enough without clearer methodological standards [19]. Causal statements in these studies are often amplified when they are cited [20]. The rapid rise in such publications raises concern about research integrity [2].

For GLP-1 RAs, FAERS analyses have reported gastrointestinal, pancreatic, biliary and psychiatric signals, usually from one main specification with sensitivity analyses [21]. Recent studies of the same events have reached different conclusions depending on their design. For suicidality, an analysis against the whole database found disproportionate reporting of suicidal ideation with semaglutide [22], whereas a comparison restricted to anti-obesity drugs and primary-suspect, US reports found none [23]. For pancreatitis, the metformin and SGLT2i benchmarks also gave signals [24], and collapsing clusters of near-identical reports removed the semaglutide pancreatitis signal in a within-class comparison [25]. For nonarteritic anterior ischaemic optic neuropathy (NAION), a FAERS signal for semaglutide appeared, driven by reports received in late 2024 [26]; a meta-analysis found raised risk in observational studies but no significant increase in randomised trials, which had few events [27]. Cohort studies with active comparators address some of the same questions, such as suicidality, with designs that FAERS cannot reproduce [28].

## 2.3 Multiverse and specification-curve analysis

When many independent teams analysed one data set to answer the same question, their estimates differed widely, mainly because of defensible differences in analytic choices [29]. Multiverse analysis makes this variation visible by running all reasonable combinations of choices on the same data [30]. Specification-curve analysis adds a display of all estimates and a joint test across specifications [31]. We did not find an application of either approach to disproportionality analysis, although our literature search was not systematic.

## 2.4 Empirical calibration with negative controls

Empirical calibration estimates the systematic error of a study design from negative controls, which are exposure–outcome pairs believed to have no causal relation. It then adjusts p-values [32] and confidence intervals [33] so that they keep their nominal error rates. The method was developed for observational studies of healthcare data. It has recently been applied to FAERS. One study calibrated drug–drug interaction signals for hypoglycaemia against 60 negative-control tests [34]. Another used empirical-null calibration with unmasking in a study of non-jaw osteonecrosis [35]. A re-analysis of central nervous system signals for androgen-receptor pathway inhibitors found that the verdict after calibration depended on how the dispersion of the null was fitted [36].

## 2.5 Research gap

These studies leave three questions open. First, how large is the variation caused by analytic choices in FAERS, and which choices drive it? Second, does calibration control false positives when it is tested against a reference set with known positive controls, and at what cost in sensitivity? Third, can a summary of many specifications identify true associations better than a single, conventional specification? The present study addresses all three.

# 3 Methods

## 3.1 Data source

We used a publicly available parsed copy of the legacy AERS and FAERS quarterly files ("FAERS Parsed", Kaggle; https://www.kaggle.com/datasets/rangan25102/faers-parsed), with demographic, drug, reaction, outcome, indication, report-source and therapy tables. It covers reports received from 2004 to 2023; the 2023 data appear incomplete (1.15 million reports, against 1.53 million in 2022). Legacy records were merged with FAERS records by harmonising identifiers (ISR, CASE, GNDR_COD) to their FAERS equivalents; legacy ISR values were offset to keep report identifiers unique. Drug names were normalised (upper case, punctuation and parenthetical text removed). Adverse events were coded as MedDRA Preferred Terms (PTs). Only reports with at least one PT were analysed. The data set held 17,035,558 reports, 61,918,368 drug records and 50,739,664 report–PT pairs covering 23,632 PTs.

## 3.2 Reference set and outcome definitions

The OMOP reference set contains 399 drug–outcome pairs for four outcomes (acute liver injury, acute kidney injury, acute myocardial infarction and upper gastrointestinal bleeding): 165 positive controls with established causal associations and 234 negative controls with no evidence of association [3]. We downloaded it from the OHDSI MethodEvaluation package. Each outcome was defined as a list of MedDRA PTs (Electronic Supplementary Material [ESM] Table S1). Each drug was matched to FAERS by its normalised ingredient name. Of 399 pairs, 391 were found; 8 (two enzyme ingredients for four outcomes) were not. We excluded 102 pairs with fewer than three exposed cases in the default specification, leaving 289 pairs (136 positive, 153 negative).

## 3.3 The multiverse of specifications

We defined five analytic choices and crossed all their levels (Table 1), giving 3 × 3 × 2 × 2 × 2 = 72 specifications per pair.

**Table 1** Analytic choices crossed in the multiverse

| Choice | Levels | Default |
|---|---|---|
| Deduplication | None; case-level (latest case version); two-stage (case-level, then demographic, drug-set and event-set match) | Two-stage |
| Drug role | PS; PS+SS; PS+SS+I | PS+SS |
| Reporter | All; healthcare professionals only | All |
| Masking | None; top 5 masking ingredients per outcome removed | None |
| Adjustment | Crude ROR; Mantel–Haenszel ROR over 75 sex × age × year strata | Crude |
| Reference group (case study only) | Whole database; SGLT2i active comparator | Whole database |

PS primary suspect, SS secondary suspect, I interacting, ROR reporting odds ratio, SGLT2i sodium–glucose cotransporter-2 inhibitors. Reference set: 72 specifications; case study: 144.

*Deduplication.* (a) None. (b) Case-level: the latest version of each case identifier. (c) Two-stage: case-level deduplication followed by removal of reports that matched another on event date, age, sex, reporter country, the set of drugs and the set of PTs, keeping the most recent [9, 10].

*Drug role.* Exposure counted when the drug was recorded as primary suspect (PS); as primary or secondary suspect (PS+SS); or as PS, SS or interacting (PS+SS+I).

*Reporter.* All reports, or only those from healthcare professionals (physician, pharmacist, other health professional).

*Masking.* For each outcome we ranked ingredients recorded as suspect in at least 20 outcome reports by their ROR. In the masked specification, all reports that listed any of the five highest-ranked ingredients as suspect were removed from the analysis, excluding the target drug itself [13]. Name variants of an ingredient were grouped.

*Adjustment.* A crude ROR, or a Mantel–Haenszel ROR [37] stratified by sex (female, male, unknown), age (<18, 18–44, 45–64, ≥65 years, unknown) and report year (≤2012, 2013–2017, 2018–2020, ≥2021, unknown), 75 strata in total. The variance of the Mantel–Haenszel estimate used the Robins–Breslow–Greenland estimator [38].

We named the specification closest to common practice the default: two-stage deduplication, PS+SS, all reporters, no masking, crude ROR. A continuity correction of 0.5 was added when any cell of the crude 2 × 2 table was zero.

## 3.4 Empirical calibration

For each specification separately, we fitted an empirical null distribution to the negative controls by maximum likelihood, assuming that the observed log ROR of a negative control is normally distributed with mean μ and variance σ² + SE², where SE is its own standard error [32]. Calibrated two-sided p-values were then computed for all pairs from z = (log ROR − μ)/√(σ² + SE²). A negative control used to fit the null would score itself too favourably, so each negative control was scored with a null fitted to the other negative controls (leave-one-out).

## 3.5 Performance measures

For each specification we computed: the area under the receiver operating characteristic curve (AUC) of the log ROR for separating positive from negative controls; sensitivity, the share of positive controls with p < 0.05 and ROR > 1; specificity, one minus the share of negative controls with p < 0.05 and ROR > 1; and the type I error, the share of negative controls with p < 0.05 in either direction. Each was computed with uncalibrated and calibrated p-values. AUC confidence intervals came from 1000 bootstrap resamples of pairs.

We pre-specified three per-pair summaries of the multiverse: the calibrated robustness score (CRS), the share of the 72 specifications with calibrated p < 0.05 and ROR > 1; the median calibrated z; and the share of specifications with uncalibrated p < 0.05 and ROR > 1. Our hypothesis was that the CRS would discriminate better than the default specification. Differences in AUC from the default were tested with a paired bootstrap of 2000 resamples. A pair showed a direction flip when at least one specification gave a significant (uncalibrated p < 0.05) ROR above 1 and another a significant ROR below 1.

## 3.6 Variance decomposition

For each pair, the 72 log RORs form a balanced full-factorial design. We computed the sum of squares of each choice's main effect and assigned the remainder to interactions. Each share was divided by the total sum of squares, averaged over pairs, and rescaled to 100%.

## 3.7 Case study: GLP-1 receptor agonists

Exposure was any GLP-1 RA (semaglutide, liraglutide, dulaglutide, exenatide, lixisenatide, albiglutide or tirzepatide, by ingredient and brand name; ESM Table S2). We studied eight events, each defined by a PT list (ESM Table S2): pancreatitis, gastrointestinal obstruction or hypomotility, gallbladder disease, nausea or vomiting, diabetic ketoacidosis (DKA), genital mycotic infection, suicidality, and ischaemic optic neuropathy. DKA and genital mycotic infection are labelled adverse reactions of sodium–glucose cotransporter-2 inhibitors (SGLT2is) and served as comparator-dependent checks.

The multiverse added a sixth choice, the reference group: the whole database, or an active comparator of SGLT2i reports (empagliflozin, dapagliflozin, canagliflozin, ertugliflozin, bexagliflozin, sotagliflozin and their combinations) [16, 17]. In the comparator specification, reports mentioning both classes were excluded and the ROR compared GLP-1 RA reports with SGLT2i reports. This gave 144 specifications. Calibration used 20 negative-control outcomes chosen for having no plausible causal relation with either class (for example ingrowing nail, tooth fracture and carpal tunnel syndrome; ESM Table S3); 19 were present in the data. The null was fitted per specification across these outcomes.

## 3.8 Software and reporting

All analyses were run in Python 3 (NumPy, pandas, SciPy, matplotlib) on a standard Kaggle CPU notebook without a GPU; the full run took 37.4 minutes. The code is available (see Data availability). We followed the READUS-PV guideline [18]; the checklist is in ESM Table S4.

# 4 Results

## 4.1 Data and deduplication

Case-level deduplication removed 318 of 17,035,558 reports, leaving 17,035,240; the merged files thus held almost no repeated case versions. Two-stage deduplication removed a further 312,692 reports (1.8%), leaving 16,722,548.

## 4.2 Variation across specifications

The AUC of individual specifications ranged from 0.784 to 0.870 (median 0.819; Fig. 1). The default specification had an AUC of 0.827 (95% CI 0.777–0.870). The best specification (case-level deduplication, PS only, all reporters, no masking, Mantel–Haenszel) reached 0.870, 0.043 above the default (paired bootstrap 95% CI 0.013–0.077). The worst used no deduplication, PS+SS+I, healthcare-professional reports only, masking and Mantel–Haenszel adjustment.

![](../figures/fig1_auc_specs.png){width=8.4cm}

**Fig. 1** Discrimination of positive from negative controls in the OMOP reference set (289 pairs) by each of 72 analysis specifications, ranked by area under the receiver operating characteristic curve (AUC) of the log reporting odds ratio. The diamond marks the default specification. Horizontal lines show the AUC of two multiverse summaries per pair: the median calibrated z, and the calibrated robustness score (share of specifications with calibrated p < 0.05 and reporting odds ratio > 1).

Drug role was the most influential choice (Table 2). Specifications restricted to primary-suspect drugs had a mean AUC of 0.843, compared with 0.811 for PS+SS and 0.808 for PS+SS+I. Restricting to healthcare-professional reports lowered the mean AUC from 0.837 to 0.805, and masking lowered it from 0.826 to 0.815. Adjustment and deduplication changed the mean AUC by 0.001 or less.

**Table 2** Performance on the OMOP reference set (289 pairs) by level of each analytic choice

| Choice | Level | n | Mean AUC | Median type I error, uncalibrated | Median type I error, calibrated | Median sensitivity, uncalibrated | Median sensitivity, calibrated |
|---|---|---|---|---|---|---|---|
| Deduplication | None | 24 | 0.820 | 59.3% | 5.2% | 0.732 | 0.224 |
|  | Case-level | 24 | 0.821 | 59.3% | 5.2% | 0.732 | 0.224 |
|  | Two-stage | 24 | 0.821 | 59.8% | 5.2% | 0.732 | 0.228 |
| Drug role | PS | 24 | 0.843 | 46.3% | 4.5% | 0.654 | 0.284 |
|  | PS+SS | 24 | 0.811 | 60.8% | 5.2% | 0.754 | 0.195 |
|  | PS+SS+I | 24 | 0.808 | 62.3% | 5.4% | 0.761 | 0.191 |
| Reporter | All | 36 | 0.837 | 61.8% | 5.2% | 0.779 | 0.199 |
|  | HCP only | 36 | 0.805 | 57.6% | 5.2% | 0.721 | 0.246 |
| Masking | None | 36 | 0.826 | 61.5% | 5.2% | 0.732 | 0.239 |
|  | Masked | 36 | 0.815 | 57.6% | 5.3% | 0.732 | 0.202 |
| Adjustment | Crude | 36 | 0.821 | 58.5% | 5.2% | 0.728 | 0.246 |
|  | MH | 36 | 0.820 | 59.7% | 5.3% | 0.738 | 0.191 |

AUC area under the receiver operating characteristic curve, n number of specifications, HCP healthcare professionals, MH Mantel–Haenszel, PS primary suspect, SS secondary suspect, I interacting. Type I error: share of 153 negative controls with p < 0.05; sensitivity: share of 136 positive controls with p < 0.05 and ROR > 1. Calibrated values for negative controls are leave-one-out.

The same ordering appeared in the variance of the log ROR within pairs (Fig. 2). Drug role explained a mean 42.0% of the variance, reporter type 29.0%, adjustment 11.7%, masking 9.4% and interactions 8.2%; deduplication explained 0.6%.

![](../figures/fig2_variance.png){width=8.4cm}

**Fig. 2** Share of the variance in log reporting odds ratios explained by each analytic choice, averaged over 289 reference-set pairs (72 specifications each) and over eight GLP-1 receptor agonist events (144 specifications each). Shares are main effects in a balanced factorial design; the remainder is attributed to interactions. GLP-1 RA glucagon-like peptide-1 receptor agonists.

Results could change direction. For 29 of 289 pairs (10.0%), at least one specification gave a significant ROR above 1 and another a significant ROR below 1. One hundred pairs were significant in some specifications but not in others. Of 153 negative controls, 61 had a significant ROR above 1 in at least one specification. Of 136 positive controls, 72 were significant with ROR above 1 in all 72 specifications.

## 4.3 Type I error and calibration

Without calibration, a median 59.3% of negative controls had p < 0.05 (range across specifications 32.7–70.6%; Fig. 3). In the default specification, 70.6% did: 38 negative controls had a significant ROR above 1 and 70 a significant ROR below 1. The type I error was lowest when only primary-suspect drugs counted (median 46.3%, against 60.8% for PS+SS and 62.3% for PS+SS+I).

![](../figures/fig3_tradeoff.png){width=8.4cm}

**Fig. 3** False-positive rate on 153 negative controls against sensitivity on 136 positive controls for each of 72 specifications, before (circles) and after (squares) empirical calibration. Grey lines join the two results of each specification. The dotted line marks the nominal 5% rate. Calibrated false-positive rates are leave-one-out.

The empirical null was shifted downward and wide. In the default specification, μ was −0.257 and σ 1.09; across specifications μ ranged from −0.876 to −0.05 and σ from 0.863 to 1.158. A σ near 1 means that systematic error in a negative control's log ROR is of the order of a factor of e (2.7) in either direction.

After calibration, the leave-one-out type I error had a median of 5.2% (range 3.6–6.1%), close to the nominal 5%. This came at a cost (Fig. 3). Median sensitivity fell from 0.732 to 0.224 (range 0.632–0.794 uncalibrated; 0.176–0.331 calibrated), while specificity rose from a range of 0.686–0.939 to 0.964–0.987. In the default specification, sensitivity fell from 0.772 to 0.221 and specificity rose from 0.752 to 0.974.

By outcome, the default specification discriminated well for gastrointestinal bleeding (AUC 0.925) and acute kidney injury (0.933), and less well for acute liver injury (0.739) and acute myocardial infarction (0.678).

## 4.4 Multiverse summaries

The calibrated robustness score did not support our hypothesis. Its AUC was 0.677 (95% CI 0.633–0.723), 0.150 below the default specification (paired bootstrap 95% CI −0.197 to −0.103; Fig. 1). The median calibrated z (AUC 0.829; difference +0.002, 95% CI −0.016 to 0.020) and the share of specifications with an uncalibrated signal (AUC 0.838; difference +0.011, −0.019 to 0.043) performed no differently from the default. The CRS loses information because few positive controls reach calibrated significance in any specification: it has many ties at zero.

## 4.5 Case study: GLP-1 receptor agonists

The reference group explained 66.2% of the variance in log RORs, reporter type 27.6% and interactions 4.4%; drug role, adjustment, masking and deduplication together explained under 2% (Fig. 2). Calibration against the 19 negative-control outcomes reduced the share of negative controls with p < 0.05 from 45.7% to 7.1%. Fitted null means ranged from −1.19 to 0.39 and standard deviations from 0 to 0.66.

Three events gave consistent harmful signals in all 144 specifications after calibration: pancreatitis, gastrointestinal obstruction and gallbladder disease (Table 3, Fig. 4). The size of the pancreatitis ROR depended on the reference group: median 21.63 against the database and 4.13 against SGLT2is (Fig. 5b). Nausea or vomiting was signalled in 92% of specifications.

**Table 3** GLP-1 receptor agonists: reporting odds ratios across 144 specifications

| Event | Median ROR, all specifications | Median ROR, database reference | Median ROR, SGLT2i reference | Calibrated signal, ROR > 1 (% of specifications) | Calibrated signal, ROR < 1 (% of specifications) | Significant in both directions, uncalibrated |
|---|---|---|---|---|---|---|
| Pancreatitis | 9.48 | 21.63 | 4.13 | 100 | 0 | No |
| Gallbladder disease | 5.09 | 4.54 | 5.60 | 100 | 0 | No |
| GI obstruction or hypomotility | 3.58 | 2.31 | 6.50 | 100 | 0 | No |
| Nausea or vomiting | 3.91 | 4.12 | 3.67 | 92 | 0 | No |
| Diabetic ketoacidosis | 0.28 | 4.65 | 0.03 | 50 | 50 | Yes |
| Suicidality | 0.57 | 0.24 | 1.61 | 8 | 19 | Yes |
| Ischaemic optic neuropathy | 1.53 | 0.67 | 3.38 | 0 | 0 | No |
| Genital mycotic infection | 0.11 | 0.83 | 0.02 | 0 | 58 | No |

GI gastrointestinal, ROR reporting odds ratio, SGLT2i sodium–glucose cotransporter-2 inhibitor. Calibrated signal: calibrated p < 0.05, using a per-specification empirical null fitted to 19 negative-control outcomes.

![](../figures/fig4_glp1_crs.png){width=8.4cm}

**Fig. 4** Share of 144 specifications in which each event gave a calibrated signal (calibrated p < 0.05) for GLP-1 receptor agonists, with reporting odds ratio above 1 (right, solid) or below 1 (left, hatched). DKA diabetic ketoacidosis, GI gastrointestinal.

![](../figures/fig5_spec_curves.png){width=17.4cm}

**Fig. 5** Specification curves for GLP-1 receptor agonists and (a) suicidality and (b) pancreatitis. Upper panels: reporting odds ratio (ROR) and 95% confidence interval for each of 144 specifications, sorted by ROR, on a log scale; marker shape and colour give the calibrated result. Lower panels: the analytic choices of each specification. HCP healthcare professional, MH Mantel–Haenszel, PS primary suspect, SS secondary suspect, I interacting, SGLT2i sodium–glucose cotransporter-2 inhibitors.

Two events changed direction with the reference group. For DKA, the median ROR was 4.65 against the database and 0.03 against SGLT2is: harmful in half the specifications and protective in the other half. For suicidality, the median ROR was 0.24 against the database and 1.61 against SGLT2is (Fig. 5a); after calibration, 8% of specifications gave a harmful signal and 19% a protective one, and most gave none. Genital mycotic infection was protective in 58% of specifications, as expected against an SGLT2i comparator. Ischaemic optic neuropathy gave no calibrated signal in any specification; its median ROR was 0.67 against the database and 3.38 against SGLT2is, and the default specification rested on 13 exposed cases.

# 5 Discussion

## 5.1 Main findings

Across 72 defensible specifications of the same analysis, discrimination between known positive and negative controls ranged from an AUC of 0.784 to 0.870. Within pairs, which drug roles count as exposure and which reporters are included mattered most; deduplication, the step most often discussed in methods sections, mattered least in these data. One pair in ten could be made significant in either direction by choosing the specification. Without calibration, most negative controls were statistically significant in every specification. Empirical calibration brought the false-positive rate to near 5%, but sensitivity fell to about one in four. A pre-specified score that counts calibrated signals across the multiverse did worse than a single default specification.

## 5.2 Interpretation

The dominance of drug role is consistent with how FAERS is coded. Concomitant and secondary suspect drugs are listed because they were taken, not because the reporter suspected them; including them adds exposure that is mostly unrelated to the event and pulls RORs toward the confounding structure of polypharmacy. Restricting to primary-suspect drugs gave both the highest AUC and the lowest type I error. A similar effect of drug role on a signal has been reported for ranitidine [14]. Restricting to healthcare-professional reports reduced discrimination, probably because it removes many true positive reports along with stimulated or lower-quality ones; its effect on the type I error was small. Because the share of professional reports can differ several-fold between drugs [15], this restriction also changes who is being compared.

Deduplication changed little because the parsed files already held almost one version per case. In data sets with more duplication, or where litigation drives many near-identical reports, its effect could be larger [9]. Other approaches remove far more reports: the FDA's linkage pipeline marks roughly one report in six as a duplicate [11], and the effect of deduplication on individual estimates can be large and pair-specific [12, 25]. Our two-stage rule needed exact matches on several fields and probably missed many duplicates, so the small share of variance we attribute to deduplication applies to this rule, not to deduplication in general.

Masking changed RORs but lowered the mean AUC in our data; removing the strongest competitors for an outcome also removes a share of the background, and the benefit described in earlier work [13] may depend on the outcome and the masking rule.

The empirical null quantifies how far disproportionality estimates are from a causal null even for pairs with no relation. The null mean was below zero in every specification, so negative controls tended to have RORs below 1. One reason is competition: an outcome's reports are dominated by the drugs that cause it, which lowers the share for every other drug. The null standard deviation near 1 was larger than any standard error, so the uncertainty of a disproportionality estimate is mostly systematic, not sampling, error. This supports the view that statistical significance alone should not define a signal in FAERS [1, 19].

Calibration is not free. With σ near 1, an estimate must exceed the null by roughly two standard deviations, which few true positives do. Our results agree with a recent re-analysis that found that conclusions after calibration depend on details of the null fit [36]. Analysts who calibrate should report both calibrated and uncalibrated results and the fitted null, and treat calibration as a check on false positives rather than as a signal-detection rule.

The negative result for the CRS is informative. A multiverse is useful for showing fragility, not for creating a better classifier by vote counting. A summary that keeps the size of the estimate, such as the median calibrated z, did as well as the best single choice without requiring one to be picked in advance.

## 5.3 The GLP-1 case study

The case study shows how one choice can decide the answer. For suicidality, which is also the subject of active comparator cohort studies [28], the sign of the ROR depended on whether the comparison was with the whole database or with SGLT2is. Neither gives a causal estimate: the database comparison is affected by the differing reporting populations, and the SGLT2i comparison by that class's own profile. Published FAERS studies of GLP-1 RAs and suicidality show the same split between designs [22, 23]. DKA and genital mycotic infections behaved as expected for events caused by the comparator, which supports the direction of the comparator analysis but also shows that it measures relative, not absolute, reporting. Pancreatitis, gastrointestinal obstruction and gallbladder disease were robust to every choice, in agreement with other FAERS analyses [21, 24]; their magnitude, however, varied five-fold with the reference group. Positive pancreatic signals for comparator drugs [24] and the loss of the semaglutide pancreatitis signal after collapsing near-identical reports [25] argue for caution about the size of this signal. Ischaemic optic neuropathy rested on few cases, and the multiverse gives no support for a signal in these data. This should not be read as evidence against an association: our data end in 2023, whereas the FAERS signal for semaglutide was driven by reports received in late 2024 [26], and pooled observational studies suggest raised risk [27].

## 5.4 Recommendations

Based on these findings, we suggest that FAERS disproportionality studies (i) state each analytic choice and justify it, as READUS-PV asks [18]; (ii) report the range of estimates across the main alternatives, at least for drug role, reporter type and reference group, preferably as a specification curve; (iii) include negative controls and report calibrated estimates with the fitted null; and (iv) avoid language that treats a single significant ROR as evidence of risk [20].

## 5.5 Strengths and limitations

The study used the whole of FAERS and a public reference set, crossed all levels of five common choices, and scored calibration without reusing negative controls for their own evaluation. The code runs on an ordinary CPU in under 40 minutes.

There are several limitations. First, our deduplication rules were simple compared with probabilistic record linkage [10, 11]. Second, the OMOP reference set was built for longitudinal healthcare data, and some of its labels may be wrong for spontaneous reports; misclassified controls would reduce AUCs. Third, outcomes were defined by PT lists, not Standardised MedDRA Queries. Fourth, only 289 of 399 pairs had at least three exposed cases. Fifth, the GLP-1 negative-control outcomes were chosen by us without formal clinical review and may not share the systematic error of the events of interest. Sixth, ingredient grouping in the masking step did not merge all brand names with their ingredients (for example, Pradaxa appeared beside dabigatran, and three propoxyphene products were counted separately), so fewer than five distinct ingredients were sometimes removed. Seventh, we studied the ROR only; shrinkage measures may behave differently. Eighth, the multiverse covered five choices; others, such as indication restriction, time windows or the event definition itself, could widen the range further. Finally, all estimates come from spontaneous reports and do not measure incidence or causation.

# 6 Conclusions

In FAERS, the result of a disproportionality analysis depends strongly on which drug roles count as exposure, which reporters are included and, for drug-class comparisons, which reference group is used. Uncalibrated p-values are unreliable: more than half of negative controls are significant. Empirical calibration restores nominal error rates but detects few true associations. Studies should report the range of results across specifications and calibrated estimates, not a single significant ROR.

# Declarations

**Funding:** No funding was received for the conduct of this study or the preparation of this article.

**Conflicts of interest/Competing interests:** Dadi Ramesh and Madhu declare that they have no competing interests relevant to the content of this article.

**Ethics approval:** Not applicable. The study used publicly available, de-identified data.

**Consent to participate:** Not applicable.

**Consent for publication:** Not applicable.

**Availability of data and material:** FAERS quarterly data files are publicly available from the US Food and Drug Administration; the parsed copy used here is available at https://www.kaggle.com/datasets/rangan25102/faers-parsed. The OMOP reference set is available in the OHDSI MethodEvaluation package. Result tables are provided in the ESM.

**Code availability:** The analysis code, figure code and result tables are available at https://github.com/RAMESHDADI/Drug-paper.

**Author contributions:** Dadi Ramesh: conceptualisation, methodology, software, formal analysis, writing – original draft. Madhu: validation, investigation, writing – review and editing. Both authors read and approved the final version.

**Acknowledgements:** The authors thank the US Food and Drug Administration for making FAERS data publicly available, the Observational Health Data Sciences and Informatics (OHDSI) community for the OMOP reference set, and the contributor of the parsed FAERS dataset on Kaggle. The information in FAERS does not represent the opinion of the FDA.

# References

1. Bate A, Evans SJW. Quantitative signal detection using spontaneous ADR reporting. Pharmacoepidemiol Drug Saf. 2009;18:427–36. https://doi.org/10.1002/pds.1742.
2. Spick M, Onoja A, Harrison C, et al. Quantifying new threats to health and biomedical literature integrity from rapidly scaled publications and problematic research. J Clin Epidemiol. 2026;193:112203. https://doi.org/10.1016/j.jclinepi.2026.112203.
3. Ryan PB, Schuemie MJ, Welebob E, et al. Defining a reference set to support methodological research in drug safety. Drug Saf. 2013;36(Suppl 1):S33–47. https://doi.org/10.1007/s40264-013-0097-8.
4. Evans SJ, Waller PC, Davis S. Use of proportional reporting ratios (PRRs) for signal generation from spontaneous adverse drug reaction reports. Pharmacoepidemiol Drug Saf. 2001;10:483–6. https://doi.org/10.1002/pds.677.
5. van Puijenbroek EP, Bate A, Leufkens HGM, et al. A comparison of measures of disproportionality for signal detection in spontaneous reporting systems for adverse drug reactions. Pharmacoepidemiol Drug Saf. 2002;11:3–10. https://doi.org/10.1002/pds.668.
6. Bate A, Lindquist M, Edwards IR, et al. A Bayesian neural network method for adverse drug reaction signal generation. Eur J Clin Pharmacol. 1998;54:315–21. https://doi.org/10.1007/s002280050466.
7. Norén GN, Hopstadius J, Bate A. Shrinkage observed-to-expected ratios for robust and transparent large-scale pattern discovery. Stat Methods Med Res. 2013;22:57–69. https://doi.org/10.1177/0962280211403604.
8. Harpaz R, DuMouchel W, LePendu P, et al. Performance of pharmacovigilance signal-detection algorithms for the FDA adverse event reporting system. Clin Pharmacol Ther. 2013;93:539–46. https://doi.org/10.1038/clpt.2013.24.
9. Hauben M, Reich L, DeMicco J, Kim K. "Extreme duplication" in the US FDA Adverse Events Reporting System database. Drug Saf. 2007;30:551–4. https://doi.org/10.2165/00002018-200730060-00009.
10. Kreimeyer K, Menschik D, Winiecki S, et al. Using probabilistic record linkage of structured and unstructured data to identify duplicate cases in spontaneous adverse event reporting systems. Drug Saf. 2017;40:571–82. https://doi.org/10.1007/s40264-017-0523-4.
11. Kreimeyer K, Spiker J, Dang O, et al. Deduplicating the FDA adverse event reporting system with a novel application of network-based grouping. J Biomed Inform. 2025;165:104824. https://doi.org/10.1016/j.jbi.2025.104824.
12. Her JS, Han JH, Yoon JH, et al. Sensitivity of disproportionality estimates to deduplication strategies in the FDA Adverse Event Reporting System: a comparative methods study. Drug Saf. 2026. https://doi.org/10.1007/s40264-026-01761-8.
13. Maignen F, Hauben M, Hung E, et al. Assessing the extent and impact of the masking effect of disproportionality analyses on two spontaneous reporting systems databases. Pharmacoepidemiol Drug Saf. 2014;23:195–207. https://doi.org/10.1002/pds.3529.
14. Rathod M, Kadari M, Mohan HR, et al. Disproportionality analysis of FAERS data divergence and a systematic review of comparative safety studies: lessons learned from the example of ranitidine and cancer risk. Drug Saf. 2026. https://doi.org/10.1007/s40264-026-01730-1.
15. Liu X, Wang W. Real-world adverse event reporting patterns of tirzepatide versus semaglutide: a stratified study of general and healthcare professional cohorts in FAERS. Diabetes Obes Metab. 2026;28:11721–34. https://doi.org/10.1111/dom.71373.
16. Michel C, Scosyrev E, Petrin M, Schmouder R. Can disproportionality analysis of post-marketing case reports be used for comparison of drug safety profiles? Clin Drug Investig. 2017;37:415–22. https://doi.org/10.1007/s40261-017-0503-6.
17. Gravel CA, Douros A. Considerations on the use of different comparators in pharmacovigilance: a methodological review. Br J Clin Pharmacol. 2023;89:2671–6. https://doi.org/10.1111/bcp.15802.
18. Fusaroli M, Salvo F, Begaud B, et al. The reporting of a disproportionality analysis for drug safety signal detection using individual case safety reports in pharmacovigilance (READUS-PV): development and statement. Drug Saf. 2024;47:575–84. https://doi.org/10.1007/s40264-024-01421-9.
19. Hammad TA, Naylor M, Ely DM, et al. Exploring the complexities of disproportionality analysis in pharmacovigilance: reflections on the READUS-PV guideline and a call to action. Front Pharmacol. 2025;16:1573353. https://doi.org/10.3389/fphar.2025.1573353.
20. Bernardeau C, Revol B, Salvo F, et al. Are causal statements reported in pharmacovigilance disproportionality analyses using individual case safety reports exaggerated in related citations? Drug Saf. 2025;48:679–88. https://doi.org/10.1007/s40264-025-01524-x.
21. Xu S. Safety signals of GLP-1 receptor agonists: a multi-method pharmacovigilance analysis of FAERS (2018–2025) with sensitivity-stratified prioritisation, notoriety-bias assessment, and cross-database validation. Diabetes Obes Metab. 2026;28:9251–64. https://doi.org/10.1111/dom.71138.
22. Katranski J, Liang S, Morris D, et al. Psychiatric adverse events linked to glucagon-like peptide 1 analogues: a disproportionality analysis in American, Canadian and Australian adverse event databases. Int J Clin Pharm. 2025;47:1739–47. https://doi.org/10.1007/s11096-025-01943-x.
23. Seijas-Amigo J, Salgado-Barreira Á, Rodriguez-Penas D, et al. Comparative pharmacovigilance analysis of suicidality-related adverse events among GLP-1 and non-GLP-1 anti-obesity drugs in the FDA Adverse Event Reporting System. Int J Clin Pharm. 2026;48:1026–35. https://doi.org/10.1007/s11096-026-02099-y.
24. Wu Y, Li K, Wang Y, et al. Pancreatic and biliary safety signals of GLP-1 receptor agonists and tirzepatide: a disproportionality analysis of FAERS reports. Front Endocrinol (Lausanne). 2026;17:1941948. https://doi.org/10.3389/fendo.2026.1941948.
25. Anwar A. Duplicate-report clustering and within-class safety signals for GLP-1 receptor agonists: a FAERS disproportionality analysis, 2021–2024. J Pharm Pract. 2026. https://doi.org/10.1177/08971900261515330.
26. Procacci A, Poluzzi E, De Ponti F, et al. Disproportionality analysis on semaglutide and nonarteritic anterior ischemic optic neuropathy in the FDA adverse event reporting system: an emerging pharmacovigilance signal? Obes Res Clin Pract. 2025;19:178–80. https://doi.org/10.1016/j.orcp.2025.03.001.
27. Liu Z, Raveendran D, Fourlanos S, et al. Rate and risk of nonarteritic anterior ischemic optic neuropathy with semaglutide use for diabetes and weight loss: a systematic review and meta-analysis. Ophthalmology. 2026;133:589–98. https://doi.org/10.1016/j.ophtha.2025.12.022.
28. Shapiro SB, Yin H, Yu OHY, et al. Glucagon-like peptide-1 receptor agonists and risk of suicidality among patients with type 2 diabetes: active comparator, new user cohort study. BMJ. 2025;388:e080679. https://doi.org/10.1136/bmj-2024-080679.
29. Silberzahn R, Uhlmann EL, Martin DP, et al. Many analysts, one data set: making transparent how variations in analytic choices affect results. Adv Methods Pract Psychol Sci. 2018;1:337–56. https://doi.org/10.1177/2515245917747646.
30. Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W. Increasing transparency through a multiverse analysis. Perspect Psychol Sci. 2016;11:702–12. https://doi.org/10.1177/1745691616658637.
31. Simonsohn U, Simmons JP, Nelson LD. Specification curve analysis. Nat Hum Behav. 2020;4:1208–14. https://doi.org/10.1038/s41562-020-0912-z.
32. Schuemie MJ, Ryan PB, DuMouchel W, et al. Interpreting observational studies: why empirical calibration is needed to correct p-values. Stat Med. 2014;33:209–18. https://doi.org/10.1002/sim.5925.
33. Schuemie MJ, Hripcsak G, Ryan PB, et al. Empirical confidence interval calibration for population-level effect estimation studies in observational healthcare data. Proc Natl Acad Sci U S A. 2018;115:2571–7. https://doi.org/10.1073/pnas.1708282114.
34. Bafail DA. Potential drug–drug interaction reporting signals for hypoglycemia, neuroglycopenic events, and falls or injury with antidiabetic drugs: a multilayer signal-detection and prioritization study of the FDA adverse event reporting system. Front Pharmacol. 2026;17:1940061. https://doi.org/10.3389/fphar.2026.1940061.
35. Qi L, Qiu Y, Wang X, et al. Glucocorticoid-centered drug spectrum of non-jaw osteonecrosis, a FAERS pharmacovigilance study with independent validation in Canada Vigilance and JADER. Front Pharmacol. 2026;17:1977191. https://doi.org/10.3389/fphar.2026.1977191.
36. İnkaya A, Güngör HS. Empirical-null calibration challenges comparative CNS safety signals for androgen-receptor pathway inhibitors: a FAERS re-analysis. Pharmaceuticals (Basel). 2026;19:1213. https://doi.org/10.3390/ph19081213.
37. Mantel N, Haenszel W. Statistical aspects of the analysis of data from retrospective studies of disease. J Natl Cancer Inst. 1959;22:719–48. https://doi.org/10.1093/jnci/22.4.719.
38. Robins J, Breslow N, Greenland S. Estimators of the Mantel–Haenszel variance consistent in both sparse data and large-strata limiting models. Biometrics. 1986;42:311–23. https://doi.org/10.2307/2531052.

# Electronic Supplementary Material

ESM 1 (Word document) contains Supplementary Tables S1–S7:

- Table S1. MedDRA Preferred Terms defining the four OMOP outcomes.
- Table S2. GLP-1 RA and SGLT2i names, and Preferred Terms defining the eight case-study events.
- Table S3. Negative-control outcomes for the case study (20 candidates; 19 found).
- Table S4. READUS-PV reporting map.
- Table S5. Performance of all 72 specifications on the OMOP reference set.
- Table S6. Multiverse summary for each of the 289 reference-set pairs.
- Table S7. Masking ingredients removed for each outcome.

ESM 2 and ESM 3 (CSV files) are machine-readable copies of Tables S5 and S6.
