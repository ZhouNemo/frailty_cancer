# HPFS data preparation

Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study  
Nemo Zhou · 2026-12-12

## Run from the FASRC RStudio Console

```r
source("~/Frailty/Code/1_data preparation/00_run_data_preparation.R")
main()
```

The runner starts a separate Rscript process for each step, prints elapsed seconds and stops at the first failure. Sourcing any script only loads its packages and definitions. To run one script directly, source it and call its own `main()`. Source the runner again before using a range.

| Runner call | Use |
|---|---|
| `main(start_step = 8)` | Refresh merged covariates through the sample counts after preparing steps 01–07 |
| `main(9, 12)` | Rebuild cancer linkage through baseline covariates using the saved step 08 panel |
| `main(13)` | Refresh the counts only, using existing data from the same run |
| `main(3, 3)` | Recalculate diet only. Run 08–13 afterward to propagate changes |

Rerun from the earliest affected step when an input changes. A partial run uses the earlier files already on disk. There is no automatic dependency resolution. Use a full run the first time. The runner never starts the diagnostic preview, matching or modeling.

## Files in execution order

Intermediate filenames below are relative to `Data/intermediate/`. Reruns replace the named outputs. The original project-root files and backup directory are never used. No intermediate CSV exports are required.

| Script | Inputs and work | Output | Previous step |
|---|---|---|---|
| [00_run_data_preparation.R](00_run_data_preparation.R) | Run the requested inclusive range | Console status | New |
| [01_extract_questionnaires.R](01_extract_questionnaires.R) | Read 18 biennial questionnaires from 1986 through 2020 with corresponding dictionaries. Extract fields for 04 and 08. | 01_questionnaires.rds | 0 Rmd |
| [02_extract_covariates.R](02_extract_covariates.R) | Extract baseline, follow-up, activity, anthropometrics, smoking, race and deaths via hpfs. Read the nine original nutrient layouts separately for calories, blanks, saturated fat, cholesterol and alcohol. | 02_covariates.rds | 0.1, 0.2 and repeated loaders |
| [03_construct_ahei.R](03_construct_ahei.R) | Read FFQs, adjusted and unadjusted nutrients, early meat files and SAS food lists. Keep component values for the alcohol-excluded score. | Data/AHEI_longitudinal_1986_2018.rds | 0.3 |
| [04_construct_fi_items.R](04_construct_fi_items.R) | Combine 01 and 02 to create 28 harmonized deficits. Use the former step 2 definitions. | 04_fi_items_wide.rds | 1, 2, 3 |
| [05_create_longitudinal_panel.R](05_create_longitudinal_panel.R) | Reshape 04 and join baseline and participation information from 02. | 05_fi_long.rds | 4 |
| [06_impute_fi_items.R](06_impute_fi_items.R) | Impute activity using limitations, carry forward one cycle, then maintain chronic disease history on participating visits. | 06_fi_imputed.rds | 5 |
| [07_compute_fi.R](07_compute_fi.R) | Use 06 to determine cycle availability, retain participating visits, and calculate full FI and categories. | 07_fi_scored.rds | 6 |
| [08_merge_covariates.R](08_merge_covariates.R) | Join 01, 02 and 03 to 07. Use current smoking once and retain alcohol separately. | 08_fi_covariates.rds | 7, 7.1 retired, 7.2 and 7.4 |
| [09_merge_cancer_records.R](09_merge_cancer_records.R) | Link the March 2024 all-cancer file to 08 by ID. Keep a linkage flag for 13. | 09_fi_cancer_records.rds | 7.3 |
| [10_compute_fi_without_cancer.R](10_compute_fi_without_cancer.R) | Recompute the FI from 09 without the cancer deficit. Drop the reporting flag. | 10_fi_without_cancer.rds | 8 |
| [11_classify_cancer_events.R](11_classify_cancer_events.R) | Reconcile ICD-185 reports in 10 with pcacasefile2020_260929.rds before first-event classification. Preserve original dates and same-month ties. | 11_fi_classified.rds | 9 |
| [12_add_baseline_covariates.R](12_add_baseline_covariates.R) | Add 1986 nutrients and living arrangement to 11. Replace the canonical file only after writing the new panel. | Data/FI_longitudinal_1986_2020_IMPUTED_Cancer.rds | 10 |
| [13_generate_sample_flow.R](13_generate_sample_flow.R) | Summarize 04–07, 09 and the final panel for the manuscript. | Sample-flow CSV and RDS below | New |
