# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Purpose: Add prostate casefile fields to the canonical FI participant-cycle panel.
# Compare diagnosis months before borrowing stage or treatment from the casefile.
# Run in the FASRC RStudio R Console by pasting this complete file.

prostate_merge <- local({
  # 1. Settings
  replace_canonical <- FALSE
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
  
  # Restrict the linkage to ICD-9 185 at the earliest recorded cancer month.
  # This includes ties with another cancer site in the same month.
  index <- unique(fi[c("id", "cancer_index_dateca", "cancer_index_icds")])
  stopifnot(anyDuplicated(index$id) == 0L)
  first_prostate <- !is.na(index$cancer_index_dateca) &
    grepl("(^|;)185(;|$)", index$cancer_index_icds)
  index <- index[first_prostate, , drop = FALSE]
  
  casefile_row <- match(as.character(index$id), as.character(casefile$id))
  casefile_month <- as.numeric(as.character(casefile$date[casefile_row]))
  index_month <- as.numeric(as.character(index$cancer_index_dateca))
  linked <- !is.na(casefile_row) & !is.na(casefile_month) & casefile_month == index_month
  stopifnot(any(linked))
  
  linkage_counts <- c(
    index_prostate_cases = nrow(index),
    linked_same_month = sum(linked),
    id_absent_from_casefile = sum(is.na(casefile_row)),
    casefile_month_missing = sum(!is.na(casefile_row) & is.na(casefile_month)),
    diagnosis_month_differs = sum(!is.na(casefile_month) & casefile_month != index_month)
  )
  print(linkage_counts)
  different_month <- !is.na(casefile_month) & casefile_month != index_month
  if (any(different_month)) {
    month_difference <- casefile_month[different_month] - index_month[different_month]
    cat("\nMost common diagnosis-month differences (casefile minus FI index)\n")
    print(head(sort(table(month_difference), decreasing = TRUE), 15L))
  }
  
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
    stage_label <- names(value_labels)[match(stage_label, as.character(value_labels))]
  }
  if (!is.null(clinical_tnm_labels)) {
    stage_label <- unname(clinical_tnm_labels[as.character(clinical_tnm)])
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
  stage_ready <- all(stage_label[!is.na(clinical_tnm)] %in% names(clinical_stage_groups))
  clinical_stage <- unname(clinical_stage_groups[stage_label])
  if (!stage_ready) {
    clinical_stage[] <- NA_character_
    message("TNM labels need review. Raw stage will be saved in the preview.")
    print(table(clinical_tnm, useNA = "ifany"))
  }
  
  # 5. Check and save the enriched panel
  # Expand the verified person-level matches across existing FI rows.
  matched_fi_row <- match(as.character(fi$id), as.character(index$id[linked]))
  matched_casefile_row <- casefile_row[linked][matched_fi_row]
  added <- casefile[matched_casefile_row, prostate_fields, drop = FALSE]
  names(added) <- paste0("prostate_", names(added))
  added$prostate_stage_group <- clinical_stage[matched_casefile_row]
  added$prostate_primary_treatment <- primary_treatment[matched_casefile_row]
  stopifnot(!any(names(added) %in% names(fi)))
  
  enriched_fi <- fi
  enriched_fi[names(added)] <- added
  stopifnot(identical(enriched_fi[names(fi)], fi))
  
  # Count people, since the merged dataset has several rows for most people.
  cat("\nClinical stage among linked index cases\n")
  print(table(clinical_stage[casefile_row[linked]], useNA = "always"))
  cat("\nPrimary treatment among linked index cases\n")
  print(table(primary_treatment[casefile_row[linked]], useNA = "always"))
  
  output_path <- preview_path
  if (replace_canonical) {
    if (!stage_ready) stop("Review the clinical TNM labels before replacing the canonical RDS.")
    if (any(unmapped_treatment & linked_casefile)) {
      stop("Review unmapped primary treatments among linked cases before replacing the canonical RDS.")
    }
    stopifnot(identical(tools::md5sum(fi_path), input_md5))
    backup_path <- tempfile(
      "FI_longitudinal_1986_2020_IMPUTED_Cancer_before_prostate_",
      tmpdir = data_dir, fileext = ".rds"
    )
    stopifnot(file.copy(fi_path, backup_path, overwrite = FALSE))
    message("Original backed up at ", backup_path)
    output_path <- fi_path
  }
  
  temporary_output <- tempfile("prostate_merge_", tmpdir = data_dir, fileext = ".rds")
  saveRDS(enriched_fi, temporary_output)
  stopifnot(
    identical(tools::md5sum(fi_path), input_md5),
    file.rename(temporary_output, output_path)
  )
  message("Saved ", output_path)
  invisible(linkage_counts)
})
