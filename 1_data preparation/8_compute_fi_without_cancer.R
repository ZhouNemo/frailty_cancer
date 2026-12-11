# =============================================================================
# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Script: 09_compute_fi_without_cancer.R
# Author: Nemo Zhou
# Date started: Unknown (pre-existing script before documentation standard was applied)
# Date last updated: 2026-12-10 (cluster paths)
# Purpose: Compute the cancer-excluded outcome and write the canonical cancer panel.
# Execution: Nemo-run dataset rebuild; source() defines main() without writing data.
# =============================================================================
# 1. Settings ---------------------------------------------------------
project_dir <- Sys.getenv(
  "HPFS_PROJECT_ROOT",
  path.expand("~/Frailty")
)
data_dir <- file.path(project_dir, "Data")
results_dir <- file.path(project_dir, "Results", "cancer", "data")
visuals_dir <- file.path(project_dir, "Results", "cancer", "visuals")

# 2. Packages -------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(readr)
library(lubridate)

# 3. Main workflow -------------------------------------------------------------
# Read the complete task here. The supporting functions are defined below.
main <- function() {
  data_dir <- hpfs_paths()$data
  # 3.1. Load data
  input <- readRDS(file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED.rds"))
  # 3.2. Check inputs
  # Check the preparation stage before overwriting a file used by later steps.
  require_preparation_input(input, "cancer_records")
  # 3.3. Prepare data
  result <- {
    fi_data <- input
    # Cancer is the exposure in this study, so exclude it from the frailty score.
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
    fi_final
  }
  # 3.4. Save outputs
  # This filename is reused in the preparation sequence; the input-stage check comes first.
  output_path <- file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds")
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, output_path)
  invisible(result)
}

# 4. Supporting functions ------------------------------------------------------
require_preparation_input <- function(data, stage) {
  if (!is.data.frame(data) ||
    !"id" %in% names(data)) stop("Expected a data frame containing id for ", stage, call. = FALSE)
  wide_items <- grep("[0-9]{2}$", names(data), value = TRUE)
  if (stage == "raw_wide" &&
    ("cycle" %in% names(data) ||
      !length(wide_items) ||
      any(grepl("^fi_", wide_items))))
    stop("Expected unrenamed wide FI items. Run 01_construct_fi_items.R first.", call. = FALSE)
  if (stage == "renamed_wide" &&
    ("cycle" %in% names(data) ||
      !any(grepl("^fi_.*[0-9]{2}$", names(data)))))
    stop("Expected renamed wide FI items. Run 02_rename_fi_items.R first.", call. = FALSE)
  if (!stage %in% c("raw_wide", "renamed_wide") &&
    (!"cycle" %in% names(data) ||
      !any(grepl("^fi_", names(data)))))
    stop("Expected a long person-cycle FI panel for ", stage, call. = FALSE)
  required <- switch(
    stage,
    scored = "fi_score",
    cancer_records = "cancer_dateca",
    nocancer = "fi_score_nocancer",
    classified = c("fi_score_nocancer", "cancer_index_dateca"),
    baseline = c(
      "fi_score_nocancer",
      "cancer_index_dateca",
      "base_calor",
      "base_sat",
      "base_diet_chol",
      "base_nblnk",
      "base_alco",
      "base_living"
    ),
    character()
  )
  missing <- setdiff(required, names(data))
  if (length(missing)) stop(
    "Wrong preparation stage: missing ",
    paste(missing, collapse = ", "),
    call. = FALSE
  )
  invisible(data)
}

hpfs_paths <- function(root = project_dir) {
  list(project = root, data = file.path(root, "Data"),
    results = file.path(root, "Results", "cancer", "data"),
    visuals = file.path(root, "Results", "cancer", "visuals"))
}

if (sys.nframe() == 0L) main()
