# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Purpose: Link prostate casefile fields to the FI panel and update the prostate
# index month in the preview dataset. Keep the original month for comparison.

main <- function() {
  # 1. Settings
  casefile_path <- Sys.getenv("HPFS_PROSTATE_CASEFILE")
  raw_root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")

  # For an unlabelled tnmclin field, fill this in using verified source codes.
  # Names are raw codes, and values are the corresponding clinical TNM labels.
  clinical_tnm_labels <- NULL

  # 2. Load data
  project_root <- normalizePath(
    Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"),
    mustWork = TRUE
  )
  checkout <- normalizePath(file.path(project_root, "Code"), mustWork = TRUE)
  git_root <- system2(
    "git", c("-C", shQuote(checkout), "rev-parse", "--show-toplevel"),
    stdout = TRUE
  )
  stopifnot(identical(git_root, checkout))

  data_dir <- file.path(project_root, "Data")
  fi_path <- file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds")
  preview_path <- file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer_prostate_preview.rds")

  if (!nzchar(casefile_path)) {
    prostate_dir <- file.path(raw_root, "HPFS", "Endpoint", "Cancer", "Prostate")
    candidates <- list.files(
      prostate_dir, pattern = "^pcacasefile2020_260929[.]rds$",
      recursive = TRUE, full.names = TRUE
    )
    if (length(candidates) != 1L) {
      stop("Set HPFS_PROSTATE_CASEFILE to the full path to pcacasefile2020_260929.rds.")
    }
    casefile_path <- candidates[[1L]]
  }

  # Hold the input fingerprint through the validation and saving steps.
  input_md5 <- tools::md5sum(fi_path)
  fi <- readRDS(fi_path)
  casefile <- readRDS(casefile_path)

  # 3. Check inputs and link the index prostate cases
  fi_fields <- c("id", "cycle", "cancer_index_dateca", "cancer_index_icds")
  prostate_fields <- c("date", "nodxdt", "conf", "tnmclin", "tnmstageinc", "primtx", "primtxdate")
  stopifnot(
    all(fi_fields %in% names(fi)),
    all(c("id", prostate_fields) %in% names(casefile)),
    !anyNA(fi$id),
    !anyNA(as.character(casefile$id)),
    anyDuplicated(fi[c("id", "cycle")]) == 0L,
    anyDuplicated(as.character(casefile$id)) == 0L
  )

  # Identify prostate index cases using the original classification, including
  # same-month ties. The date update does not reclassify other cancer events.
  index <- unique(fi[c("id", "cancer_index_dateca", "cancer_index_icds")])
  stopifnot(anyDuplicated(index$id) == 0L)
  first_prostate <- !is.na(index$cancer_index_dateca) &
    grepl("(^|;)185(;|$)", index$cancer_index_icds)
  index <- index[first_prostate, , drop = FALSE]

  casefile_row <- match(as.character(index$id), as.character(casefile$id))
  casefile_date <- casefile$date[casefile_row]
  casefile_month <- suppressWarnings(as.numeric(as.character(casefile_date)))
  index_month <- as.numeric(as.character(index$cancer_index_dateca))
  linked <- !is.na(casefile_row)
  stopifnot(any(linked))
  if (any(!is.na(casefile_date) & (!is.finite(casefile_month) |
                                  casefile_month != trunc(casefile_month)))) {
    stop("A nonmissing casefile diagnosis date is not an integer month.", call. = FALSE)
  }
  stopifnot(is.numeric(fi$cancer_index_dateca), all(is.finite(index_month)))

  # An ID match supplies stage and treatment even if the casefile date is missing.
  has_casefile_month <- linked & !is.na(casefile_month)
  same_month <- has_casefile_month & casefile_month == index_month
  different_month <- has_casefile_month & !same_month
  updated_month <- index_month
  updated_month[has_casefile_month] <- casefile_month[has_casefile_month]
  date_source <- rep("Original FI index", nrow(index))
  date_source[has_casefile_month] <- "Prostate casefile"

  linkage_counts <- c(
    index_prostate_cases = nrow(index),
    casefile_id_matched = sum(linked),
    casefile_month_agrees = sum(same_month),
    casefile_month_replaces_original = sum(different_month),
    original_month_used_casefile_date_missing = sum(linked & !has_casefile_month),
    original_month_used_id_absent = sum(!linked)
  )
  print(linkage_counts)
  if (any(different_month)) {
    month_difference <- casefile_month[different_month] - index_month[different_month]
    cat("\nMost common diagnosis-month differences (casefile minus FI index)\n")
    print(head(sort(table(month_difference), decreasing = TRUE), 15L))
  }
  first_study_month <- (1988L - 1900L) * 12L + 1L
  last_study_month <- (2020L - 1900L) * 12L + 12L
  cat("\nIndex month inside 1988–2020 before and after date update\n")
  print(table(
    original = index_month >= first_study_month & index_month <= last_study_month,
    updated = updated_month >= first_study_month & updated_month <= last_study_month
  ))

  # 4. Prepare primary treatment and clinical stage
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
  linked_casefile <- seq_len(nrow(casefile)) %in% casefile_row[linked]
  if (any(unmapped_treatment)) {
    cat("\nUnmapped primary treatment values and labels\n")
    unmapped_values <- data.frame(
      value = treatment_value[unmapped_treatment],
      label = treatment_label[unmapped_treatment],
      linked = linked_casefile[unmapped_treatment],
      n = 1L
    )
    print(aggregate(n ~ value + label + linked, data = unmapped_values, FUN = sum))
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
  if (any(unmapped_stage & linked_casefile)) {
    message("Unmapped clinical TNM values among linked cases are retained as raw stage fields.")
    print(table(stage_label[unmapped_stage & linked_casefile]))
  }

  # 5. Check and save the preview
  # Apply the case-level dates across the existing participant-cycle rows.
  index_row <- match(as.character(fi$id), as.character(index$id))
  is_prostate_row <- !is.na(index_row)
  matched_casefile_row <- casefile_row[index_row]
  added <- casefile[matched_casefile_row, prostate_fields, drop = FALSE]
  names(added) <- paste0("prostate_", names(added))
  added$prostate_stage_group <- clinical_stage[matched_casefile_row]
  added$prostate_primary_treatment <- primary_treatment[matched_casefile_row]
  added$prostate_casefile_linked <- !is.na(matched_casefile_row)
  added$prostate_index_date_source <- date_source[index_row]
  added$cancer_index_dateca_original <- fi$cancer_index_dateca
  stopifnot(!any(names(added) %in% names(fi)))

  enriched_fi <- fi
  enriched_fi[names(added)] <- added
  enrich_month <- fi$cancer_index_dateca
  if (is.integer(enrich_month)) updated_month <- as.integer(updated_month)
  enrich_month[is_prostate_row] <- updated_month[index_row[is_prostate_row]]
  enriched_fi$cancer_index_dateca <- enrich_month
  original_columns <- setdiff(names(fi), "cancer_index_dateca")
  stopifnot(
    identical(enriched_fi[original_columns], fi[original_columns]),
    identical(enriched_fi$cancer_index_dateca_original, fi$cancer_index_dateca),
    identical(enrich_month[!is_prostate_row], fi$cancer_index_dateca[!is_prostate_row])
  )

  # Count people, since the merged dataset has several rows for most people.
  cat("\nClinical stage among linked index cases\n")
  print(table(clinical_stage[casefile_row[linked]], useNA = "always"))
  cat("\nPrimary treatment among linked index cases\n")
  print(table(primary_treatment[casefile_row[linked]], useNA = "always"))

  temporary_output <- tempfile("prostate_merge_", tmpdir = data_dir, fileext = ".rds")
  on.exit(unlink(temporary_output), add = TRUE)
  saveRDS(enriched_fi, temporary_output)
  if (!identical(tools::md5sum(fi_path), input_md5)) {
    stop("The canonical FI data changed during the merge. Rerun the merge.", call. = FALSE)
  }
  if (!file.rename(temporary_output, preview_path)) {
    stop("Could not replace the prostate preview dataset.", call. = FALSE)
  }
  message("Saved ", preview_path)
  invisible(linkage_counts)
}

tabulate_prostate_preview <- function(study_window_only = TRUE) {
  project_root <- Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty")
  fi <- readRDS(file.path(
    project_root, "Data", "FI_longitudinal_1986_2020_IMPUTED_Cancer_prostate_preview.rds"
  ))
  fields <- c(
    "id", "cancer_index_dateca_original", "cancer_index_dateca",
    "prostate_index_date_source", "prostate_casefile_linked",
    "prostate_stage_group", "prostate_primary_treatment"
  )
  if (!all(fields %in% names(fi))) {
    stop("Run the updated merge before tabulating the preview.", call. = FALSE)
  }

  # Use the original diagnosis window to compare counts in the same cohort.
  cases <- unique(fi[!is.na(fi$prostate_index_date_source), fields, drop = FALSE])
  stopifnot(anyDuplicated(cases$id) == 0L)
  if (study_window_only) {
    original_year <- 1900L + (cases$cancer_index_dateca_original - 1L) %/% 12L
    cases <- cases[original_year %in% 1988:2020, , drop = FALSE]
  }
  linked <- cases$prostate_casefile_linked
  stopifnot(nrow(cases) > 0L, !anyNA(linked), any(linked))

  group_table <- function(group, levels) {
    group <- factor(group, levels = levels)
    stopifnot(!anyNA(group))
    n_all <- as.integer(table(group))
    n_linked <- as.integer(table(group[linked]))
    data.frame(
      group = levels,
      n_all = n_all,
      pct_all = round(100 * n_all / nrow(cases), 1),
      n_linked = n_linked,
      pct_linked = round(100 * n_linked / sum(linked), 1)
    )
  }

  stage <- as.character(cases$prostate_stage_group)
  stage[stage %in% "Localized"] <- "Localized nonadvanced"
  stage[stage %in% c("Locally advanced", "Node-positive/metastatic")] <- "Other"
  stage[is.na(stage)] <- "Missing stage"

  treatment <- as.character(cases$prostate_primary_treatment)
  treatment[treatment %in% "Active surveillance/watchful waiting"] <-
    "Active surveillance or watchful waiting"
  treatment[is.na(treatment)] <- "Missing"

  stage_counts <- group_table(stage, c("Localized nonadvanced", "Other", "Missing stage"))
  treatment_counts <- group_table(treatment, c(
    "Surgery", "Radiotherapy", "Androgen deprivation",
    "Active surveillance or watchful waiting", "Other/rare", "Missing"
  ))
  cat("Prostate index cases:", nrow(cases), "\nCasefile ID matches:", sum(linked), "\n")
  cat("\nDiagnosis date source\n")
  print(table(
    source = cases$prostate_index_date_source,
    changed = cases$cancer_index_dateca != cases$cancer_index_dateca_original
  ))
  cat("\nClinical stage\n")
  print(stage_counts, row.names = FALSE)
  cat("\nPrimary treatment\n")
  print(treatment_counts, row.names = FALSE)
  invisible(list(stage = stage_counts, treatment = treatment_counts))
}

if (sys.nframe() == 0L) main()
