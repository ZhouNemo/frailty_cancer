# Missingness over questionnaire cycles

Run after preparation step 12, independently of matching. In the cluster R console use

```r
source("~/Frailty/Code/3_EDA/3.1_missingness_over_cycles.R")
tables <- main()
```

The script uses dplyr and ggplot2. HPFS_PROJECT_ROOT defaults to ~/Frailty. It aligns Data/intermediate/05_fi_long.rds with Data/FI_longitudinal_1986_2020_IMPUTED_Cancer.rds by ID and cycle. Each denominator covers retained participants in that cycle, including baseline and linked participants without a cancer date. It excludes nonparticipating visits. The analytic_cycle flag marks 1988, 1992, …, 2020.

The following tables are replaced in Results/cancer/data/EDA on each run. The same tables are saved together in missingness_over_cycles.rds. Plots display in interactive sessions.

- FI_missingness_by_cycle.csv reports missing cancer-excluded scores and missing item responses separately. Before imputation a score is missing when no noncancer item is observed. After imputation the saved score determines missingness.
- FI_item_missingness_by_cycle.csv reports each of 27 items. Both stages use items observed at least once before imputation in that cycle. The pooled item denominator is respondents times available items. All-blank items have undefined percentages at both stages. The observed count still shows any later carry-forward. The data alone cannot distinguish an omitted question from complete nonresponse.
- covariate_missingness_by_cycle.csv covers race, marital status, living arrangement, pack-years and category, and observed, cumulative and baseline AHEI. Missing includes NA, blanks and Missing labels. Current AHEI is scheduled every four years from 1986 to 2018. Other cycles have no denominator for that measure.

# Matching and modeling paths

Each 2_matching builder requires Data/intermediate/09_fi_cancer_records.rds from the same run as the final panel. The builders exclude linked people with no reconciled cancer date before determining eligibility. Regenerate matched inputs before fitting. The old 3_joint_modeling/3.1 through 3.6 scripts now reside in 5_joint_modeling as 5.1 through 5.6 with unchanged suffixes. Historical fingerprints remain unchanged.
