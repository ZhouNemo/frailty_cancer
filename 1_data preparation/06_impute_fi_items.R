# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Impute the 28 deficits chronologically before filtering on participation.

library(dplyr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  fi_long_final <- readRDS(file.path(intermediate, "05_fi_long.rds"))
  # The full list of 28 FI items
  fi_items <- c(
    "fi_cancer", "fi_chol", "fi_hbp", "fi_clau", "fi_pe", "fi_visual", "fi_cad", "fi_cvd",
    "fi_gout", "fi_hfra", "fi_ost", "fi_arth", "fi_dvrt", "fi_ulcer", "fi_ucol",
    "fi_park", "fi_db", "fi_asthma",
    "fi_antidepressant", "fi_tranq", "fi_polypharmacy",
    "fi_stairs", "fi_balance", "fi_pace",
    "fi_act_score", "fi_tv_score", "fi_abnormal_bmi_score", "fi_wtloss_score"
  )

  # Diseases that are irreversible (Excluding 'fi_cancer' per instructions)
  disease_vars <- c(
    "fi_chol", "fi_hbp", "fi_clau", "fi_pe", "fi_visual", "fi_cad", "fi_cvd",
    "fi_gout", "fi_hfra", "fi_ost", "fi_arth", "fi_dvrt", "fi_ulcer", "fi_ucol",
    "fi_park", "fi_db", "fi_asthma"
  )

  # 1. Keep baseline for every ID. Sort across the century boundary before lagging.
  fi_imputed <- fi_long_final %>%
    mutate(
      participated = if_else(cycle == "86", 1, participated),
      year_num = if_else(as.integer(cycle) >= 86, 1900L, 2000L) + as.integer(cycle)
    ) %>%
    arrange(id, year_num) %>%
    group_by(id) %>%
    # 2. Severe functional limitations imply low activity when activity is missing.
    mutate(
      fi_act_score = case_when(
        is.na(fi_act_score) & (fi_balance %in% 1 | fi_pace %in% 1 | fi_stairs %in% 1) ~ 1.0,
        TRUE ~ fi_act_score
      )
    ) %>%
    # 3. Carry a value forward by one questionnaire only.
    mutate(across(all_of(fi_items), ~ ifelse(is.na(.) & !is.na(lag(.)), lag(.), .))) %>%
    # 4. Retain chronic disease history on returned questionnaires. Exclude cancer here.
    mutate(across(all_of(disease_vars), ~ {
      ever_had <- cummax(ifelse(is.na(.), 0, .))

      ifelse(ever_had == 1 & participated == 1, 1.0, .)
    })) %>%
    ungroup() %>%
    select(-year_num)

  target <- file.path(intermediate, "06_fi_imputed.rds")
  saveRDS(fi_imputed, target)
  message("Saved ", target)
  invisible(target)
}

if (sys.nframe() == 0L) main()
