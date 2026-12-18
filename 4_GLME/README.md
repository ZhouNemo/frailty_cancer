# GLME covariate specifications

**Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study**
Nemo Zhou · December 18, 2026

This document specifies the planned adjustment for the frailty trajectory models. It describes how to construct covariates after risk-set matching. It does not change matching eligibility, existing model fits or the joint-model specification.

## 1. Adjustment sets

Each fully adjusted model includes age at index, race, calendar period of index, marital status, living arrangement, smoking history and one alcohol-excluded AHEI measure. Keep alcohol in the prepared dataset and omit it from these models.

| Analysis | Marital status, living arrangement and pack-year category | Alcohol-excluded AHEI |
|---|---|---|
| Primary | Update through two analytical FI cycles before index (−8 years) | Cumulative mean through the preceding FFQ (−10 years) |
| Shorter lag | Update through one analytical FI cycle before index (−4 years) | Cumulative mean through the preceding FFQ (−6 years) |
| Fixed baseline | 1986 responses only | 1986 score only |
| Most recent diet | Same as primary | Most recent available score through the primary FFQ cutoff (−10 years) |

Each sensitivity analysis changes the indicated feature of the primary model separately. Lags are nominal differences between scheduled questionnaire years. A missed questionnaire does not move the scheduled cutoff.

## 2. Data and unit of analysis

- Use the [prepared panel](../1_data%20preparation/README.md) in `Data/FI_longitudinal_1986_2020_IMPUTED_Cancer.rds` for the participant's biennial covariate history. It contains participating cycles from 1986 through 2020. FI is computed biennially, including in FFQ years.
- Use `Data/AHEI_longitudinal_1986_2018.rds` for the complete dietary history. Count each available participant–FFQ score once, including when the corresponding FI row is absent.
- Use the [matching outputs](../2_matching/) for the assignment ledger, assigned index, matched groups and eligible FI observations. Preserve existing outcome and censoring rules. The analytical FI cycles are 1988, 1992, 1996, 2000, 2004, 2008, 2012, 2016 and 2020.
- Retrieve histories by participant ID. Apply cutoffs separately for each `trajectory_id` and observation cycle. A participant can serve as a control in several sets and later become a case. Each control uses the matched case's index date and index cycle for that assignment.

## 3. Fixed terms in every analysis

| Term | Definition |
|---|---|
| Age at index | Use continuous `index_age_z` from matching. Age in years is `(index_date - dbmy09) / 12` using the participant's own birth month. Retain the matching reference mean and SD across sensitivity analyses. |
| Race | Use the fixed categorical `base_race` derived from the participant's race. |
| Calendar period | Derive `index_period` from the actual assigned index year. Use 1988–1999 as reference, 2000–2009 and 2010–2020. Include a categorical main effect. |

Use the assigned **year** for calendar period and the assigned **cycle** for freezing. For example, a 1999 diagnosis belongs to the first calendar period and maps to the 2000 analytical cycle. The fixed-baseline analysis retains age and calendar period at index.

## 4. Questionnaire-cycle cutoffs

Use the `index_cycle` assigned by matching, the first scheduled analytical cycle in or after the diagnosis year. Convert two-digit cycles to four-digit years before ordering. Do not count backwards through a participant's observed visits.

| Index cycle | Primary social and smoking | Primary FFQ | Shorter social and smoking | Shorter FFQ |
|---|---:|---:|---:|---:|
| 1988 | 1986 | 1986 | 1986 | 1986 |
| 1992 | 1988 | 1986 | 1988 | 1986 |
| 1996 | 1988 | 1986 | 1992 | 1990 |
| 2000 | 1992 | 1990 | 1996 | 1994 |
| 2004 | 1996 | 1994 | 2000 | 1998 |
| 2008 | 2000 | 1998 | 2004 | 2002 |
| 2012 | 2004 | 2002 | 2008 | 2006 |
| 2016 | 2008 | 2006 | 2012 | 2010 |
| 2020 | 2012 | 2010 | 2016 | 2014 |

For 1992, only one earlier analytical cycle exists, so use 1988 and its preceding 1986 FFQ. For 1988, use baseline. These exceptions apply to the study calendar. If a participant lacks an eligible response, do not move the cutoff forward.

## 5. Updating, carrying forward and freezing

At each FI observation, use the **earlier of the observation year and the applicable cutoff year** as the last eligible year. Search all eligible questionnaire cycles from 1986 through that year, inclusive. Handle each variable independently.

| Covariate | Time-varying rule | Fixed 1986 source |
|---|---|---|
| Marital status | Latest available `marital_status` | `base_marital` |
| Living arrangement | Latest available `living_arr` | `base_living` |
| Smoking history | Latest available `pckgr` using the HPFS pack-year categories | `base_pckgr` |
| Cumulative AHEI | Arithmetic mean of available `ahei_noal` scores through the eligible year | `base_ahei_noal` |
| Most recent AHEI | Latest available `ahei_noal` through the eligible year | `base_ahei_noal` |

Use the harmonized categories from preparation. AHEI is a continuous 0–100 score. Retrieve baseline AHEI from the prepared panel if absent from the matched file. For cumulative AHEI, average original assessments only. Averaging repeated `cumavg_ahei_noal` values would give earlier assessments extra weight.

Before freezing, carry forward the last available response without a maximum gap. Once frozen, ignore later updates. Never use a later response to fill an earlier observation. Do not substitute a later response for a missing 1986 baseline value.

**Example.** For a 2016 index cycle, a 2000 FI observation can use social and smoking responses through 2000 and diet through 1998. At the 2008 FI observation and thereafter, the primary model uses responses through 2008 and diet through 2006. If living arrangement was missing in 2008 but observed in 2006, carry the 2006 response forward. If the 2006 FFQ was missing, the latest diet score can come from 2002 or earlier. The cumulative mean uses each available score through 2006 once.

## 6. Residual missingness and reporting

Treat NA, blanks and explicit `Missing` labels as missing. Never assume a missing smoking category means never smoked. An unscheduled FFQ is not a missed dietary response.

1. If a required covariate has no available value throughout the eligible history, exclude that assignment from the corresponding adjusted analysis.
2. If only early FI observations lack prior information, omit those observations and retain later complete ones. An assignment with no complete FI observations cannot contribute to that model.
3. For the baseline sensitivity analysis, exclude assignments missing any required baseline value. Assess completeness separately for each specification.
4. Leave the original assignments and matched outcomes intact. Report losses by analysis and role using separate counts for unique participants, assignments and FI observations. Track matched sets that lose a case or all controls. Specify their handling before fitting.
5. Record source cycles, carry-forward duration, frozen values and residual missingness. For cumulative diet, retain the latest contributing FFQ year and number of contributing assessments. Distinguish gaps due to missing responses from the planned freeze.

The [full-cohort EDA](../3_EDA/README.md) describes availability before matching. Use the assignment ledger to quantify subsequent losses, including assignments with no eligible FI observations.
