# =============================================================================
# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Script: 10_classify_cancer_events.R
# Author: Nemo Zhou
# Date started: 2026-06-29
# Date last updated: 2026-12-10 (cluster paths)
# Purpose: Classify earliest dated cancer events; preserve input/output environment overrides.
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
  input_path <- Sys.getenv(
    "CANCER_SUBTYPE_INPUT_PATH",
    file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds")
  )
  # 3.4. Save outputs
  # This filename is reused in the preparation sequence; the input-stage check comes first.
  output_path <- Sys.getenv("CANCER_SUBTYPE_OUTPUT_PATH", input_path)
  # 3.1. Load data
  input <- readRDS(input_path)
  # 3.2. Check inputs
  # Check the preparation stage before overwriting a file used by later steps.
  require_preparation_input(input, "nocancer")
  # 5. Processing: the complete transformation is defined immediately above.
  result <- classify_cancer_events(input)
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

classify_cancer_events <- function(fi) {
  to_num <- function(x) {
    suppressWarnings(as.numeric(as.character(x)))
  }

  to01 <- function(x) {
    x <- to_num(x)
    as.integer(!is.na(x) & x == 1)
  }

  diagnosis_month <- function(yy, mm) {
    yy <- to_num(yy)
    mm <- to_num(mm)
    valid <- is.finite(yy) & yy >= 0 & yy <= 150 &
      is.finite(mm) & mm >= 1 & mm <= 12
    out <- rep(NA_real_, length(yy))
    out[valid] <- 12 * yy[valid] + mm[valid]
    out
  }

  event_site_flags <- function(icd) {
    icd <- to_num(icd)
    list(
      smoking = (!is.na(icd) &
        ((icd >= 140 & icd <= 149) | icd %in% c(150, 151, 153, 154, 155, 157, 162, 188, 189))),
      smoking_core = (!is.na(icd) &
        ((icd >= 140 & icd <= 149) | icd %in% c(150, 162, 188, 189))),
      obesity = (!is.na(icd) & icd %in% c(150, 151, 153, 154, 155, 157, 189, 203)),
      obesity_sens = (!is.na(icd) &
        icd %in% c(150, 151, 153, 154, 155, 157, 189, 191, 192, 203)),
      high_burden = (!is.na(icd) & icd %in% c(150, 151, 155, 157, 162, 191, 192)),
      high_burden_sens = (!is.na(icd) &
        icd %in% c(150, 151, 155, 157, 162, 191, 192, 204, 205, 206, 207, 208)),
      prostate = (!is.na(icd) & icd == 185)
    )
  }

  slot_names <- c("first", "second", "third", "fourth")

  person_source <- fi %>%
    distinct(id, .keep_all = TRUE) %>%
    select(
      id,
      cancer_dateca,
      cancer_icdx,
      cancer_newag,
      cancer_prosnoa1,
      cancer_status,
      all_of(unlist(lapply(slot_names, function(s) {
        paste0("cancer_", s, c("icd", "mm", "yy"))
      })))
    )

  slot_events <- bind_rows(lapply(slot_names, function(s) {
    icd_name <- paste0("cancer_", s, "icd")
    mm_name <- paste0("cancer_", s, "mm")
    yy_name <- paste0("cancer_", s, "yy")
    icd <- if (s == "first") {
      coalesce(to_num(person_source[[icd_name]]), to_num(person_source$cancer_icdx))
    } else {
      to_num(person_source[[icd_name]])
    }
    date <- diagnosis_month(person_source[[yy_name]], person_source[[mm_name]])
    # The endpoint-level date is the documented fallback for the first ICD when
    # its month/year fields are missing. Later undated ICDs remain undated.
    if (s == "first") {
      date <- ifelse(is.na(date), to_num(person_source$cancer_dateca), date)
    }
    data.frame(
      id = as.character(person_source$id),
      record_slot = s,
      icd = icd,
      event_dateca = date,
      stringsAsFactors = FALSE
    )
  }))

  raw_endpoint_events <- person_source %>%
    transmute(
      id = as.character(id),
      record_slot = "endpoint",
      icd = NA_real_,
      event_dateca = to_num(cancer_dateca)
    ) %>%
    filter(!is.na(event_dateca))

  event_records <- bind_rows(slot_events, raw_endpoint_events)

  raw_event_count <- nrow(event_records)

  undated_icd_count <- sum(!is.na(event_records$icd) & is.na(event_records$event_dateca))

  event_records <- event_records %>%
    distinct(id, icd, event_dateca, .keep_all = TRUE)

  duplicate_event_count <- raw_event_count - nrow(event_records)

  event_flags <- event_site_flags(event_records$icd)

  event_records <- event_records %>%
    mutate(
      is_smoking_event = as.integer(event_flags$smoking),
      is_smoking_core_event = as.integer(event_flags$smoking_core),
      is_obesity_event = as.integer(event_flags$obesity),
      is_obesity_sens_event = as.integer(event_flags$obesity_sens),
      is_high_burden_event = as.integer(event_flags$high_burden),
      is_high_burden_sens_event = as.integer(event_flags$high_burden_sens),
      is_prostate_event = as.integer(event_flags$prostate)
    )

  # Classify cancer using the earliest dated event. Keep all sites tied on that date; later
  # cancers do not redefine the index.
  earliest_events <- event_records %>%
    filter(!is.na(event_dateca)) %>%
    group_by(id) %>%
    filter(event_dateca == min(event_dateca)) %>%
    ungroup()

  earliest_summary <- earliest_events %>%
    group_by(id) %>%
    summarize(
      cancer_index_dateca = first(event_dateca),
      cancer_index_icds = {
        codes <- sort(unique(icd[!is.na(icd)]))
        if (length(codes)) paste(codes, collapse = ";") else NA_character_
      },
      cancer_index_n_events = n(),
      cancer_index_n_distinct_icds = n_distinct(icd[!is.na(icd)]),
      cancer_index_tie_high_burden = as.integer(any(is_high_burden_event == 1L)),
      cancer_index_tie_high_burden_sens = as.integer(any(is_high_burden_sens_event == 1L)),
      is_smoking_cancer = as.integer(any(is_smoking_event == 1L)),
      is_smoking_cancer_core = as.integer(any(is_smoking_core_event == 1L)),
      is_obesity_cancer = as.integer(any(is_obesity_event == 1L)),
      is_obesity_cancer_sens = as.integer(any(is_obesity_sens_event == 1L)),
      is_high_burden = as.integer(any(is_high_burden_event == 1L)),
      is_high_burden_sens = as.integer(any(is_high_burden_sens_event == 1L)),
      index_has_prostate = as.integer(any(is_prostate_event == 1L)),
      .groups = "drop"
    )

  earliest_summary <- earliest_summary %>%
    left_join(
      person_source %>%
        transmute(
          id,
          endpoint_prostate_agg = to01(cancer_newag),
          endpoint_prostate_indolent = as.integer(
            (to01(cancer_prosnoa1) == 1L | to01(cancer_status) == 1L) &
              to01(cancer_newag) != 1L
          )
        ),
      by = "id"
    ) %>%
    mutate(
      is_prostate_agg = as.integer(index_has_prostate == 1L & endpoint_prostate_agg == 1L),
      is_prostate_indolent = as.integer(
        index_has_prostate == 1L & endpoint_prostate_indolent == 1L
      )
    ) %>%
    select(-endpoint_prostate_agg, -endpoint_prostate_indolent, -index_has_prostate)

  classification_cols <- c(
    "cancer_index_dateca", "cancer_index_icds", "cancer_index_n_events",
    "cancer_index_n_distinct_icds", "cancer_index_tie_high_burden",
    "cancer_index_tie_high_burden_sens", "is_smoking_cancer",
    "is_smoking_cancer_core", "is_obesity_cancer", "is_obesity_cancer_sens",
    "is_high_burden", "is_high_burden_sens", "is_prostate_agg",
    "is_prostate_indolent"
  )

  fi <- fi %>%
    select(-any_of(classification_cols)) %>%
    left_join(earliest_summary, by = "id") %>%
    mutate(
      across(
        c(
          is_smoking_cancer, is_smoking_cancer_core, is_obesity_cancer,
          is_obesity_cancer_sens, is_high_burden, is_high_burden_sens,
          is_prostate_agg, is_prostate_indolent
        ),
        ~ coalesce(as.integer(.x), 0L)
      )
    )

  new_flags <- c(
    "is_smoking_cancer", "is_smoking_cancer_core", "is_obesity_cancer",
    "is_obesity_cancer_sens", "is_high_burden", "is_high_burden_sens",
    "is_prostate_agg", "is_prostate_indolent"
  )

  person_output <- fi %>% distinct(id, .keep_all = TRUE)

  stopifnot(all(c(classification_cols, new_flags) %in% names(fi)))

  stopifnot(all(!is.na(person_output$cancer_index_dateca) |
    is.na(person_output$cancer_index_icds)))

  constant_check <- fi %>%
    group_by(id) %>%
    summarize(
      n_index_dates = n_distinct(cancer_index_dateca, na.rm = TRUE),
      n_flag_patterns = n_distinct(do.call(
        paste,
        c(across(all_of(new_flags)), sep = "|")
      )),
      .groups = "drop"
    )

  stopifnot(all(constant_check$n_index_dates <= 1L))

  stopifnot(all(constant_check$n_flag_patterns <= 1L))
  fi
}

if (sys.nframe() == 0L) main()
