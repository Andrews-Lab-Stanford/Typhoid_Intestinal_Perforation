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
Statistical analysis was performed in R version 4.3.3, using the pROC package.
