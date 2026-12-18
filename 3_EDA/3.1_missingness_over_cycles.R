# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Describe FI and covariate availability among all retained participant-cycles.
# Compare the same respondents before and after logical FI imputation.

library(dplyr)
library(ggplot2)

main <- function() {
  # 1. Read the prepared cohort before any matching exclusions.
  root <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  data_dir <- file.path(root, "Data")
  output <- file.path(root, "Results", "cancer", "data", "EDA")
  panel <- readRDS(file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds"))
  before <- readRDS(file.path(data_dir, "intermediate", "05_fi_long.rds"))
  fi_items_nocancer <- c(
    "fi_chol", "fi_hbp", "fi_clau", "fi_pe", "fi_visual", "fi_cad", "fi_cvd",
    "fi_gout", "fi_hfra", "fi_ost", "fi_arth", "fi_dvrt", "fi_ulcer", "fi_ucol",
    "fi_park", "fi_db", "fi_asthma",
    "fi_antidepressant", "fi_tranq", "fi_polypharmacy",
    "fi_stairs", "fi_balance", "fi_pace",
    "fi_act_score", "fi_tv_score", "fi_abnormal_bmi_score", "fi_wtloss_score"
  )
  covariates <- c(
    "race", "marital_status", "living_arr", "pckyr", "pckgr",
    "ahei_noal", "cumavg_ahei_noal", "base_ahei_noal"
  )
  keys <- c("id", "cycle")
  if (anyDuplicated(panel[keys]) || anyDuplicated(before[keys]) ||
      nrow(anti_join(panel[keys], before[keys], by = keys)) > 0) {
    stop("Check participant-cycle keys in step 05 and the final panel.")
  }
  before <- panel[keys] %>%
    left_join(select(before, all_of(c(keys, fi_items_nocancer))), by = keys)

  # 2. Use the same denominator for both stages within each cycle.
  scores <- items <- covars <- list()
  for (year in seq(1986, 2020, 2)) {
    cycle <- sprintf("%02d", year %% 100)
    rows <- which(panel$cycle == cycle)
    n <- length(rows)
    if (!n) stop("No prepared rows for ", year)
    raw <- is.na(before[rows, fi_items_nocancer])
    imputed <- is.na(panel[rows, fi_items_nocancer])
    # Availability is inferred from observed data, not a questionnaire inventory.
    # Hold the pre-imputation item set fixed when comparing item missingness.
    available <- colSums(!raw) > 0
    for (stage in c("before", "after")) {
      missing <- if (stage == "before") raw else imputed
      no_score <- if (stage == "before") {
        rowSums(!missing) == 0
      } else {
        is.na(panel$fi_score_nocancer[rows])
      }
      key <- paste(year, stage)
      scores[[key]] <- bind_rows(
        counts(year, "fi_score_nocancer", sum(no_score), n),
        counts(year, "FI item responses", sum(missing[, available, drop = FALSE]),
               n * sum(available))
      ) %>%
        mutate(stage = stage, participants = n, items_available_before = sum(available))
      items[[key]] <- counts(year, fi_items_nocancer, colSums(missing), n * available) %>%
        mutate(stage = stage, observed_n = colSums(!missing),
               status = if_else(available, "available", "no pre-imputation observations"))
    }

    # 3. FFQs occur every four years starting in 1986. Other cycles have no current score.
    missing_n <- vapply(panel[rows, covariates], function(x) {
      sum(is.na(x) | trimws(as.character(x)) %in% c("", "Missing"))
    }, integer(1))
    scheduled <- covariates != "ahei_noal" | year %in% seq(1986, 2018, 4)
    covars[[cycle]] <- counts(year, covariates, missing_n, n * scheduled) %>%
      mutate(status = if_else(scheduled, "assessed", "FFQ not scheduled"))
  }

  # 4. Save aggregate results only. Show plots in interactive RStudio sessions.
  results <- list(
    FI_missingness_by_cycle = bind_rows(scores),
    FI_item_missingness_by_cycle = bind_rows(items),
    covariate_missingness_by_cycle = bind_rows(covars)
  )
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  for (name in names(results)) {
    write.csv(results[[name]], file.path(output, paste0(name, ".csv")), row.names = FALSE)
  }
  saveRDS(results, file.path(output, "missingness_over_cycles.rds"))
  message("Saved missingness tables in ", output)
  if (interactive()) {
    print(ggplot(bind_rows(scores), aes(year, missing_pct, colour = stage)) +
      geom_line() + geom_point() + facet_wrap(~ variable, scales = "free_y") +
      labs(x = "Questionnaire year", y = "Missing (%)") + theme_bw())
    print(ggplot(filter(bind_rows(covars), denominator > 0), aes(year, missing_pct)) +
      geom_line() + geom_point() + facet_wrap(~ variable) +
      labs(x = "Questionnaire year", y = "Missing (%)") + theme_bw())
  }
  invisible(results)
}

counts <- function(year, variable, missing_n, denominator) {
  tibble(
    year = year, analytic_cycle = year %in% seq(1988, 2020, 4),
    variable = variable, denominator = denominator,
    missing_n = ifelse(denominator > 0, as.numeric(missing_n), NA_real_),
    nonmissing_n = denominator - missing_n,
    missing_pct = 100 * missing_n / denominator
  )
}

if (sys.nframe() == 0L) main()
