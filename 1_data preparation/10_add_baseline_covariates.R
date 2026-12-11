# =============================================================================
# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Script: 11_add_baseline_covariates.R
# Author: Nemo Zhou
# Date started: 2026-07-05
# Date last updated: 2026-12-10 (cluster paths)
# Purpose: Add baseline covariates before producing the derived time-variable dataset.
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
  input <- readRDS(file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds"))
  # 3.2. Check inputs
  # Check the preparation stage before overwriting a file used by later steps.
  require_preparation_input(input, "classified")
  # 3.3. Prepare data
  result <- {
    fi_long <- input
    baseline_vars <- c(
      "base_calor",
      "base_sat",
      "base_diet_chol",
      "base_nblnk",
      "base_alco",
      "base_living"
    )

    required_source_vars <- c(
      "id",
      "cycle",
      "calor",
      "sat",
      "diet_chol",
      "nblnk",
      "alco",
      "living_arr"
    )

    missing_source_vars <- setdiff(required_source_vars, names(fi_long))

    if (length(missing_source_vars) > 0) {
      stop(
        "Missing required source variables in input dataset: ",
        paste(missing_source_vars, collapse = ", ")
      )
    }

    # Use the 1986 baseline values for adjustment rather than values collected after
    # cancer diagnosis.
    baseline_86 <- fi_long %>%
      filter(as.character(cycle) == "86")

    duplicate_baseline_ids <- baseline_86 %>%
      count(id, name = "baseline_rows") %>%
      filter(baseline_rows > 1)

    if (nrow(duplicate_baseline_ids) > 0) {
      stop(
        "Cycle 86 contains duplicate participant rows. Example duplicated ids: ",
        paste(head(duplicate_baseline_ids$id, 10), collapse = ", ")
      )
    }

    base_covariates <- baseline_86 %>%
      transmute(
        id = as.character(id),
        base_calor = as.numeric(as.character(calor)),
        base_sat = as.numeric(as.character(sat)),
        base_diet_chol = as.numeric(as.character(diet_chol)),
        base_nblnk = as.numeric(as.character(nblnk)),
        base_alco = as.numeric(as.character(alco)),
        base_living = factor(if_else(is.na(living_arr), "Missing", as.character(living_arr)))
      )

    fi_long_with_base <- fi_long %>%
      mutate(id = as.character(id)) %>%
      select(-any_of(baseline_vars)) %>%
      # Repeat each participant's baseline values across their FI observations by joining on id.
      left_join(base_covariates, by = "id")

    missing_summary <- fi_long_with_base %>%
      filter(as.character(cycle) == "86") %>%
      summarize(
        across(
          all_of(baseline_vars),
          list(
            missing_n = ~ sum(is.na(.x)),
            missing_pct = ~ round(mean(is.na(.x)) * 100, 2)
          ),
          .names = "{.col}_{.fn}"
        )
      ) %>%
      tidyr::pivot_longer(
        everything(),
        names_to = c("variable", ".value"),
        names_pattern = "(.+)_(missing_n|missing_pct)$"
      ) %>%
      arrange(match(variable, baseline_vars))

    base_living_missing_category <- sum(
      fi_long_with_base$cycle == "86" &
        !is.na(fi_long_with_base$base_living) &
        fi_long_with_base$base_living == "Missing"
    )
    fi_long_with_base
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
