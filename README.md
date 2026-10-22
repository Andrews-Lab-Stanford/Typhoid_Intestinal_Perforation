## Diagnostic accuracy of anti-HlyE and LPS antibodies in typhoid intestinal perforation in Niger

Dataset DOI: 10.5061/dryad.kprr4xhn8

### Description of the data and file structure
This analysis leveraged samples collected from a hospital-based prospective study of typhoid intestinal perforation in Galmi, a rural settlement located in the Tahoua Region of southern Niger. Patients aged 3–17 years were enrolled from August 2023 to December 2024 if they presented to or were referred to Hôpital de la SIM with a clinical diagnosis of an atraumatic acute abdomen requiring emergency laparotomy. Whole blood samples were collected into BACT/ALERT® bottles (bioMérieux, Marcy l’Étoile, France) for blood culture to isolate S. Typhi as previously described [23], and on TropBioTM filter papers (Cellabs, Brookvale, NSW, Australia) for dried blood spots (DBS) at presentation (baseline or acute stage); DBS samples were also collected within 30 days post-hospital discharge (convalescence). DBS were stored with desiccant at -20°C or lower and shipped at room temperature to the Kwame Nkrumah University of Science and Technology (KNUST) in Kumasi, Ghana, for anti-HlyE and anti-LPS antibody testing.

All participants enrolled in the parent study who underwent surgical intervention or had an available dried blood spot (DBS) sample were eligible for inclusion in this analysis. Participants with suspected typhoid-related disease but without confirmed intestinal perforation were excluded to reduce outcome misclassification in the primary diagnostic accuracy analysis. Inclusion of these participants would likely bias estimates toward reduced discrimination because some may represent true typhoid disease without pathognomonic perforation. The full analysis cohort consisted of all remaining participants, and baseline anti-HlyE and anti-LPS IgA were measured in these individuals. A nested longitudinal sub-cohort (primary analysis cohort) included participants with paired acute and convalescent samples, with anti-HlyE and anti-LPS IgA and IgG responses measured at both time points. All eligible controls were included in this analysis and TIP cases were randomly selected for this sub-cohort at a ratio of 4 cases to 1 control, while maintaining representation across all age groups (< 5, 5–10, 11–15, and > 15 years).

### Files and variables
**File**: TIP_public_dataset_deidentified.xlsx

| Variables | Descriptions |
| ----- | ----- |
|age_patient|age in years|
|Sex	|patient sex|
|case	|case = 1, confirmed alternate etiology =0|
|cohort	|case=1, confirmed ae=0, unconfirmed ae =2|
|long_analysis	| longitudinal analysis cohort|
|surgical diagnosis	|surgical diagnosis|
|other_presumed_diagnosis|	surgical diagnosis that is not captured by the predefined categories or adds further description of surgical diagnosis|
|bc_performed	|blood culture performed |
|s_typhi	|S. typhi isolated from blood culture|
|hlye_iga1|	HlyE IgA value at baseline|
|hlye_igg1|	HlyE IgG  value at baseline|
|lps_iga1|	LPS IgA value at baseline|
|lps_igg1|	LPS IgG value at baseline|
|hlye_iga2	|HlyE IgA value at convalescence|
|hlye_igg2|HlyE IgG  value at convalescence|
|lps_iga2|	LPS IgA value at convalescence|
|lps_igg2|	LPS IgG value at convalescence|

### Code/software
Statistical analysis was performed in R using the pROC package. `R/tip_analysis.R` reproduces the manuscript's tables and figures from the public dataset above.

Preprint: Ackah EB, et al. *Diagnostic accuracy of anti-HlyE and LPS antibodies in typhoid intestinal perforation in Niger.* medRxiv 2026. doi:[10.64898/2026.10.06.26364924](https://doi.org/10.64898/2026.10.06.26364924)

#### Repository layout
```
dataset/   public de-identified dataset (one row per participant)
figures/   figures as submitted with the manuscript (Fig 1 is a hand-drawn flow diagram)
R/         tip_analysis.R — the full analysis
results/   output of R/tip_analysis.R
  tables/    CSV tables
  figures/   PDF + PNG figures
  analysis_log.txt, sessionInfo.txt
```

#### Running
From the repository root:
```bash
Rscript R/tip_analysis.R
```
Required packages: `tidyverse`, `readxl`, `pROC`, `ggsci`, `gridExtra`, `ggpubr`. The committed results were generated with R 4.5.1, pROC 1.19.0.1, ggplot2 4.0.3, ggpubr 0.6.2 and ggsci 4.1.0 (full list in `results/sessionInfo.txt`). A run takes about a minute, mostly for the bootstrap confidence intervals.

#### Cohorts
- **Full cohort** (n = 389; 341 TIP, 48 controls): all participants with non-missing `case`. Only HlyE IgA and LPS IgA were measured in everyone, so full-cohort analyses are IgA only.
- **Longitudinal sub-cohort / primary analysis cohort** (n = 154; 123 TIP, 31 controls): participants with all four antigen-isotypes measured at both presentation and convalescence. The script derives this from the assay columns. The `long_analysis` flag marks 155 participants, one of whom was later excluded (`case` missing).

#### Where each manuscript item comes from
| Manuscript | Output in `results/` | Notes |
| --- | --- | --- |
| Fig 1 | `tables/Fig1_flow_counts.csv` | Counts for the flow diagram; the diagram itself is `figures/Fig 1.png` |
| Table 1 | `tables/Table1_participant_characteristics.csv`, `tables/Table1_comparative_tests.csv` | Median (IQR), n (%); Mann-Whitney / Fisher p-values |
| Fig 2 | `figures/Fig2.*` (panels `Fig2A_*`, `Fig2B_*`), `tables/Fig2_pvalues_MannWhitney.csv` | Primary analysis cohort, baseline |
| Fig 3 | `figures/Fig3.*` (panels `Fig3A_*`–`Fig3C_*`) | ROC curves, primary analysis cohort, baseline |
| Table 2 | `tables/Table2_diagnostic_performance_baseline.csv` | AUC (DeLong CI); sensitivity, specificity and balanced accuracy at the Youden threshold (2000 stratified bootstrap replicates) |
| Table S1 | `tables/TableS1_excluded_participants.csv`, `tables/TableS1b_control_diagnoses.csv` | Diagnoses of excluded participants and of controls |
| Table S2 | `tables/TableS2_BCx_confirmed_vs_not.csv` | TIP cases with vs without blood-culture confirmation |
| Fig S1 | `figures/FigS1_fullcohort_IgA.*`, `tables/FigS1_pvalues_fullcohort_IgA.csv` | Full cohort, IgA: boxplots (A–B) and ROC curves (C–E) |
| Table S3 | `tables/TableS3_diagnostic_performance_fullcohort_IgA.csv` | Full cohort, IgA |
| Fig S2 | `figures/FigS2_convalescent.*` | Presentation vs convalescence |
| Table S4 | `tables/TableS4a_diagnostic_performance_convalescence.csv`, `tables/TableS4b_AUC_presentation_vs_convalescence.csv` | Performance at convalescence; DeLong comparison of AUCs |

#### Reproducibility notes
The analysis was first run on the study's internal (identified) data files. Run on the public dataset, this script gives byte-identical output for Table 1, Table 2, Table S2, Table S3 and the Fig 2 / Fig S1 p-values. Two differences are expected:
- **Table S1 diagnoses.** In the public dataset, free-text diagnoses were collapsed into the predefined surgical-diagnosis categories for de-identification, so Table S1 lists fewer, broader rows. The totals are unchanged.
- **Convalescent bootstrap CIs (Table S4a).** The point estimates and AUC CIs are identical. Some bootstrap CIs for sensitivity, specificity and balanced accuracy differ in the second or third decimal place, because the convalescent rows are in a different order in the public file and bootstrap resampling depends on row order.

The presentation-vs-convalescence comparison (Table S4b) uses `pROC::roc.test(..., method = "delong", paired = FALSE)`, as in the manuscript analysis.
