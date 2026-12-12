# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Exclude cancer from the FI because it is the study exposure. Recompute all denominators.

library(dplyr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  input <- readRDS(file.path(intermediate, "09_fi_cancer_records.rds"))
  if (!is.data.frame(input) || !all(c("id", "cycle", "cancer_dateca") %in% names(input)) ||
    !any(startsWith(names(input), "fi_"))) {
    stop("Expected the previous preparation step's long FI panel.")
  }
  fi_data <- select(input, -any_of("endpoint_linked"))
  fi_items_nocancer <- c(
    "fi_chol", "fi_hbp", "fi_clau", "fi_pe", "fi_visual", "fi_cad", "fi_cvd",
    "fi_gout", "fi_hfra", "fi_ost", "fi_arth", "fi_dvrt", "fi_ulcer", "fi_ucol",
    "fi_park", "fi_db", "fi_asthma",
    "fi_antidepressant", "fi_tranq", "fi_polypharmacy",
    "fi_stairs", "fi_balance", "fi_pace",
    "fi_act_score", "fi_tv_score", "fi_abnormal_bmi_score", "fi_wtloss_score"
  )

  # The questionnaires ask different items across cycles. Count the items available in each cycle.
  cycle_denominators_nocancer <- fi_data %>%
    group_by(cycle) %>%
    summarize(
      across(all_of(fi_items_nocancer), ~ if_else(all(is.na(.)), 0, 1)),
      .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(items_asked_nocancer = sum(c_across(all_of(fi_items_nocancer)))) %>%
    select(cycle, items_asked_nocancer) %>%
    ungroup()

  fi_final <- fi_data %>%
    # Attach the cycle-specific item count to each participant-cycle.
    left_join(cycle_denominators_nocancer, by = "cycle") %>%
    mutate(
      # Only calculate the non-cancer metrics
      sum_deficits_nocancer = rowSums(select(., all_of(fi_items_nocancer)), na.rm = TRUE),
      n_answered_nocancer = rowSums(!is.na(select(., all_of(fi_items_nocancer)))),
      n_missing_nocancer = items_asked_nocancer - n_answered_nocancer,

      # Divide the deficit sum by answered items. If none are
      # answered, leave the score missing.
      fi_score_nocancer = if_else(
        n_answered_nocancer == 0,
        NA_real_,
        sum_deficits_nocancer / n_answered_nocancer
      ),

      # Apply the established frailty categories; the score cutpoints are unchanged.
      frailty_cat_nocancer = case_when(
        is.na(fi_score_nocancer) ~ NA_character_,
        fi_score_nocancer < 0.1 ~ "Non-frail",
        fi_score_nocancer >= 0.1 & fi_score_nocancer < 0.2 ~ "Pre-frail",
        fi_score_nocancer >= 0.2 & fi_score_nocancer < 0.3 ~ "Mildly frail",
        fi_score_nocancer >= 0.3 ~ "Mod/Sev frail"
      )
    )

  target <- file.path(intermediate, "10_fi_without_cancer.rds")
  saveRDS(fi_final, target)
  message("Saved ", target)
  invisible(target)
}

if (sys.nframe() == 0L) main()
