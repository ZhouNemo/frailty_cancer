# =============================================================================
# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Script: 9_classify_cancer_events.R
# Author: Nemo Zhou
# Purpose: Link the prostate casefile and reconcile prostate diagnosis months
# before classifying each participant's earliest dated cancers.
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
  output_path <- Sys.getenv("CANCER_SUBTYPE_OUTPUT_PATH", input_path)
  # 3.1. Load data
  input_hash <- tools::md5sum(input_path)
  input <- readRDS(input_path)
  casefile_path <- Sys.getenv("HPFS_PROSTATE_CASEFILE")
  if (!nzchar(casefile_path)) {
    raw_root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
    casefile_path <- file.path(raw_root, "HPFS", "Endpoint", "Cancer", "Prostate",
                               "2020", "pcacasefile2020_260929.rds")
  }
  casefile <- readRDS(casefile_path)
  message("Prostate casefile: ", casefile_path)

  # 3.2. Check inputs
  # Check the preparation stage before overwriting a file used by later steps.
  require_preparation_input(input, "nocancer")
  stopifnot(!anyNA(input$id), anyDuplicated(input[c("id", "cycle")]) == 0L)

  # 3.3. Reconcile prostate events and classify the first cancer.
  result <- classify_cancer_events(input, prepare_prostate_casefile(casefile))

  # 3.4. Replace the output only after validation and a successful write.
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_output <- tempfile("classified_cancer_", tmpdir = dirname(output_path))
  on.exit(unlink(temporary_output), add = TRUE)
  saveRDS(result, temporary_output)
  if (!identical(tools::md5sum(input_path), input_hash)) {
    stop("The FI input changed during cancer classification. Rerun the script.", call. = FALSE)
  }
  if (!file.rename(temporary_output, output_path)) {
    stop("Could not replace the classified FI output.", call. = FALSE)
  }
  message("Saved ", output_path)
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

classify_cancer_events <- function(fi, prostate_casefile) {
  to_num <- function(x) {
    suppressWarnings(as.numeric(as.character(x)))
  }

  to01 <- function(x) {
    x <- to_num(x)
    as.integer(!is.na(x) & x == 1)
  }

  index_icds <- function(icd) {
    codes <- sort(unique(icd[!is.na(icd)]))
    if (length(codes)) paste(codes, collapse = ";") else NA_character_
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
    ) %>%
    mutate(id = as.character(id))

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

  # Reconstruct the original index from source fields on every run. This keeps
  # a rerun independent of earlier classification outputs in the input RDS.
  original_index <- event_records %>%
    filter(!is.na(event_dateca)) %>%
    group_by(id) %>%
    filter(event_dateca == min(event_dateca)) %>%
    summarise(
      cancer_index_dateca_original = first(event_dateca),
      cancer_index_icds_original = index_icds(icd),
      .groups = "drop"
    )

  prostate_events <- slot_events %>%
    filter(icd == 185) %>%
    group_by(id) %>%
    summarise(
      prostate_all_cancer_dateca = if (all(is.na(event_dateca))) {
        NA_real_
      } else {
        min(event_dateca, na.rm = TRUE)
      },
      .groups = "drop"
    ) %>%
    left_join(prostate_casefile, by = "id") %>%
    mutate(
      prostate_casefile_linked = coalesce(prostate_casefile_linked, FALSE),
      prostate_diagnosis_dateca = coalesce(prostate_casefile_month, prostate_all_cancer_dateca),
      prostate_index_date_source = case_when(
        !is.na(prostate_casefile_month) ~ "Prostate casefile",
        !is.na(prostate_all_cancer_dateca) ~ "Original all-cancer event"
      )
    )

  # The casefile supplies one incident month per person. Replace their ICD-185
  # reports with one dated prostate event when that month is available. Leave
  # original reports in place for people without a dated casefile record.
  # If the primary ICD identifies prostate, its endpoint-level date is another
  # date for that event. Move that date too so it cannot become the first cancer
  # by itself when the casefile moves prostate later.
  replacements <- prostate_events %>%
    filter(!is.na(prostate_casefile_month)) %>%
    select(id, prostate_casefile_month) %>%
    left_join(person_source %>% transmute(
      id, endpoint_is_prostate = coalesce(to_num(cancer_icdx), to_num(cancer_firsticd)) %in% 185
    ), by = "id")

  event_records <- event_records %>%
    left_join(replacements, by = "id") %>%
    filter(is.na(prostate_casefile_month) | !icd %in% 185) %>%
    mutate(event_dateca = if_else(
      record_slot == "endpoint" & !is.na(prostate_casefile_month) &
        coalesce(endpoint_is_prostate, FALSE),
      prostate_casefile_month, event_dateca
    )) %>%
    select(id, record_slot, icd, event_dateca) %>%
    bind_rows(replacements %>% transmute(
      id, record_slot = "prostate_casefile", icd = 185, event_dateca = prostate_casefile_month
    ))

  cat("\nProstate date reconciliation\n")
  print(c(
    people_with_all_cancer_icd185 = nrow(prostate_events),
    casefile_id_matches = sum(prostate_events$prostate_casefile_linked),
    casefile_month_replaced_original = sum(
      prostate_events$prostate_casefile_month != prostate_events$prostate_all_cancer_dateca,
      na.rm = TRUE
    ),
    casefile_month_dated_an_undated_report = sum(
      !is.na(prostate_events$prostate_casefile_month) &
        is.na(prostate_events$prostate_all_cancer_dateca)
    ),
    casefile_month_missing = sum(prostate_events$prostate_casefile_linked &
                                  is.na(prostate_events$prostate_casefile_month)),
    casefile_ids_in_fi_without_icd185 = sum(
      prostate_casefile$id %in% person_source$id & !prostate_casefile$id %in% prostate_events$id
    )
  ))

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
      cancer_index_icds = index_icds(icd),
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

  person_classification <- person_source %>%
    select(id) %>%
    left_join(earliest_summary, by = "id") %>%
    left_join(original_index, by = "id") %>%
    left_join(select(prostate_events, -prostate_casefile_month), by = "id") %>%
    mutate(
      across(
        c(
          is_smoking_cancer, is_smoking_cancer_core, is_obesity_cancer,
          is_obesity_cancer_sens, is_high_burden, is_high_burden_sens,
          is_prostate_agg, is_prostate_indolent
        ),
        ~ coalesce(as.integer(.x), 0L)
      ),
      prostate_casefile_linked = coalesce(prostate_casefile_linked, FALSE)
    )

  output_columns <- setdiff(names(person_classification), "id")
  unchanged_columns <- setdiff(names(fi), output_columns)
  lookup <- match(as.character(fi$id), person_classification$id)
  stopifnot(!anyNA(lookup), anyDuplicated(person_classification$id) == 0L)
  original_fields <- fi[unchanged_columns]
  fi[output_columns] <- person_classification[lookup, output_columns, drop = FALSE]
  stopifnot(identical(fi[unchanged_columns], original_fields))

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

prepare_prostate_casefile <- function(casefile, clinical_tnm_labels = NULL) {
  raw_fields <- c("date", "nodxdt", "conf", "tnmclin", "tnmstageinc", "primtx", "primtxdate")
  stopifnot(all(c("id", raw_fields) %in% names(casefile)))
  casefile_id <- as.character(casefile$id)
  stopifnot(!anyNA(casefile_id), all(nzchar(casefile_id)), anyDuplicated(casefile_id) == 0L)
  casefile_month <- suppressWarnings(as.numeric(as.character(casefile$date)))
  if (any(!is.na(casefile$date) & (!is.finite(casefile_month) |
                                  casefile_month != trunc(casefile_month)))) {
    stop("A nonmissing casefile diagnosis date is not an integer month.", call. = FALSE)
  }

  # Group known primary treatments even when the treatment date is unavailable.
  treatment_groups <- c(
    `0` = "Other/rare", `1` = "Surgery", `2` = "Radiotherapy",
    `3` = "Radiotherapy", `4` = "Androgen deprivation", `5` = "Androgen deprivation",
    `6` = "Other/rare", `7` = "Other/rare", `8` = "Active surveillance/watchful waiting",
    `10` = "Other/rare", `11` = "Surgery", `12` = "Radiotherapy",
    `13` = "Radiotherapy", `14` = "Androgen deprivation",
    `16` = "Other/rare", `17` = "Other/rare"
  )
  treatment_codes_by_label <- c(
    "other" = "0", "other treatment" = "0", "radical prostatectomy" = "1",
    "radiation (ebrt)" = "2", "brachytherapy" = "3", "adt/hormones" = "4",
    "orchiectomy" = "5", "cryosurgery" = "6", "chemotherapy" = "7",
    "active surveillance/watchful waiting" = "8"
  )
  treatment_value <- trimws(as.character(casefile$primtx))
  treatment_label <- treatment_value
  value_labels <- attr(casefile$primtx, "labels", exact = TRUE)
  if (!is.null(value_labels)) {
    label_position <- match(treatment_value, as.character(value_labels))
    has_label <- !is.na(label_position)
    treatment_label[has_label] <- names(value_labels)[label_position[has_label]]
  }
  treatment_label <- tolower(trimws(gsub("[[:space:]]+", " ", treatment_label)))
  treatment_label <- gsub(" */ *", "/", treatment_label)
  label_without_date <- sub(" *[-–] *no date$", "", treatment_label)

  # Accept documented codes and equivalent labels from the casefile.
  treatment_code <- unname(treatment_codes_by_label[label_without_date])
  known_code <- treatment_value %in% names(treatment_groups)
  treatment_code[known_code] <- treatment_value[known_code]
  primary_treatment <- unname(treatment_groups[treatment_code])
  missing_treatment <- is.na(treatment_value) |
    treatment_label %in% c("", ".", "unknown", "unknown primary treatment", "missing")
  unmapped_treatment <- !missing_treatment & is.na(primary_treatment)
  if (any(unmapped_treatment)) {
    cat("\nUnmapped primary treatment values and labels\n")
    unmapped_values <- data.frame(
      value = treatment_value[unmapped_treatment],
      label = treatment_label[unmapped_treatment],
      n = 1L
    )
    print(aggregate(n ~ value + label, data = unmapped_values, FUN = sum))
  }

  # Use clinical TNM for stage at diagnosis across treatment groups.
  # Preserve the combined clinical/pathological field separately for review.
  clinical_tnm <- casefile$tnmclin
  stage_label <- as.character(clinical_tnm)
  value_labels <- attr(clinical_tnm, "labels", exact = TRUE)
  if (!is.null(value_labels)) {
    label_position <- match(stage_label, as.character(value_labels))
    has_label <- !is.na(label_position)
    stage_label[has_label] <- names(value_labels)[label_position[has_label]]
  }
  if (!is.null(clinical_tnm_labels)) {
    verified_label <- unname(clinical_tnm_labels[as.character(clinical_tnm)])
    has_verified_label <- !is.na(verified_label)
    stage_label[has_verified_label] <- verified_label[has_verified_label]
  }

  clinical_stage_groups <- c(
    "T1 N0 M0" = "Localized",
    "T2 not bc N0 M0 (T2 or T2a)" = "Localized",
    "T2b N0 M0" = "Localized",
    "T2c N0 M0" = "Localized",
    "T3 not b N0 M0 (T3 or T3a)" = "Locally advanced",
    "T3b N0 M0" = "Locally advanced",
    "T4 N0 M0" = "Locally advanced",
    "N1 M0" = "Node-positive/metastatic",
    "M1 (N0 or N1)" = "Node-positive/metastatic",
    "M1/N1 (Stage D cases)" = "Node-positive/metastatic",
    "Unknown" = NA_character_
  )
  stage_label <- trimws(gsub("[[:space:]]+", " ", stage_label))
  clinical_stage <- unname(clinical_stage_groups[stage_label])
  unmapped_stage <- !is.na(stage_label) & !stage_label %in% names(clinical_stage_groups)
  if (any(unmapped_stage)) {
    message("Unmapped clinical TNM values are retained as raw stage fields.")
    print(table(stage_label[unmapped_stage]))
  }

  prostate <- casefile[raw_fields]
  names(prostate) <- paste0("prostate_", raw_fields)
  prostate$id <- casefile_id
  prostate$prostate_casefile_linked <- rep(TRUE, nrow(casefile))
  prostate$prostate_casefile_month <- casefile_month
  prostate$prostate_stage_group <- clinical_stage
  prostate$prostate_primary_treatment <- primary_treatment
  prostate
}

if (sys.nframe() == 0L) main()
