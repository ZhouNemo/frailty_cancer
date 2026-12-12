# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Compute FI on participating visits using available items and the original categories.

library(dplyr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  fi_imputed <- readRDS(file.path(intermediate, "06_fi_imputed.rds"))
  fi_items <- c(
    "fi_cancer", "fi_chol", "fi_hbp", "fi_clau", "fi_pe", "fi_visual", "fi_cad", "fi_cvd",
    "fi_gout", "fi_hfra", "fi_ost", "fi_arth", "fi_dvrt", "fi_ulcer", "fi_ucol",
    "fi_park", "fi_db", "fi_asthma",
    "fi_antidepressant", "fi_tranq", "fi_polypharmacy",
    "fi_stairs", "fi_balance", "fi_pace",
    "fi_act_score", "fi_tv_score", "fi_abnormal_bmi_score", "fi_wtloss_score"
  )
  # 1. Estimate item availability across the full grid before restricting visits.
  cycle_denominators <- fi_imputed %>%
    group_by(cycle) %>%
    summarize(across(all_of(fi_items), ~ if_else(all(is.na(.)), 0, 1)), .groups = "drop") %>%
    rowwise() %>%
    mutate(items_asked = sum(c_across(all_of(fi_items)))) %>%
    select(cycle, items_asked) %>%
    ungroup()
  # 2. The personal denominator counts only answered items.
  fi_final <- fi_imputed %>%
    filter(participated == 1) %>%
    left_join(cycle_denominators, by = "cycle") %>%
    mutate(
      sum_deficits = rowSums(select(., all_of(fi_items)), na.rm = TRUE),
      n_answered = rowSums(!is.na(select(., all_of(fi_items)))),
      n_missing = items_asked - n_answered,
      fi_score = if_else(n_answered == 0, NA_real_, sum_deficits / n_answered),
      frailty_cat = case_when(
        is.na(fi_score) ~ NA_character_,
        fi_score < 0.1 ~ "Non-frail",
        fi_score >= 0.1 & fi_score < 0.2 ~ "Pre-frail",
        fi_score >= 0.2 & fi_score < 0.3 ~ "Mildly frail",
        fi_score >= 0.3 ~ "Mod/Sev frail"
      )
    )
  print(summary(fi_final$fi_score))

  target <- file.path(intermediate, "07_fi_scored.rds")
  saveRDS(fi_final, target)
  message("Saved ", target)
  invisible(target)
}

if (sys.nframe() == 0L) main()
