Dr Dadi Ramesh\
School of Computer Science and Artificial Intelligence\
SR University, Warangal, Telangana 506371, India\
d.ramesh@sru.edu.in

20 December 2026

The Editor-in-Chief\
*Drug Safety*

Dear Editor,

**Submission of an Original Research Article: "How Much Do Analytic Choices Change Disproportionality Results in FAERS? A Multiverse Analysis with Empirical Calibration, Benchmarked on the OMOP Reference Set"**

We are pleased to submit the above manuscript for consideration as an Original Research Article in *Drug Safety*.

Disproportionality analyses of the US FDA Adverse Event Reporting System (FAERS) are published in growing numbers, and most report a single combination of analytic choices. Readers cannot tell how much a result depends on those choices or how often a significant reporting odds ratio would appear for a drug–event pair with no causal relation. Our study measures both.

Using 17.0 million legacy AERS and FAERS reports, we analysed 289 drug–outcome pairs of the OMOP reference set under all 72 combinations of five common choices (deduplication, drug role, reporter type, masking and stratified adjustment). We calibrated each specification against negative controls, and we applied the same approach to GLP-1 receptor agonists with an SGLT2 inhibitor comparator. The main findings are:

- Drug-role definition and reporter type explained 42% and 29% of the variance in reporting odds ratios. Deduplication explained under 1%. One pair in ten could be made significant in either direction by changing the specification.
- Without calibration, a median 59% of negative controls were statistically significant. Empirical calibration restored a false-positive rate of about 5%, but sensitivity fell from 0.73 to 0.22.
- A pre-specified score that counted calibrated signals across specifications discriminated worse than a single default analysis. We report this negative result in full.
- In the GLP-1 case study, the choice of reference group alone reversed the direction of the results for suicidality and diabetic ketoacidosis.

We believe the work fits the journal's interest in pharmacovigilance methodology and complements the READUS-PV guideline published in *Drug Safety*. It provides quantitative evidence on which analytic choices most need to be reported and justified. The analysis code, result tables and figures are publicly available at https://github.com/RAMESHDADI/Drug-paper, and the study follows READUS-PV (checklist provided).

This manuscript has not been published and is not under consideration elsewhere. Both authors have approved the submission. The study used publicly available, de-identified data, so ethics approval was not required. No funding was received, and the authors declare no competing interests.

Thank you for considering our manuscript.

Yours sincerely,

Dr Dadi Ramesh (corresponding author)\
On behalf of both authors: Dadi Ramesh and Madhu
