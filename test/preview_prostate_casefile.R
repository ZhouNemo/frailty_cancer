# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Purpose: Tabulate reconciled prostate index cases and refresh the review copy
# from the canonical FI dataset after first-cancer classification.

main <- function() {
  # 1. Load the already classified FI dataset.
  paths <- prostate_output_paths()
  input_hash <- tools::md5sum(paths$canonical)
  fi <- readRDS(paths$canonical)

  # 2. Tabulate the reconciled cohort before saving the review copy.
  tabulate_prostate_cases(fi, study_window_only = TRUE)

  # 3. Replace the preview after validation and a successful write.
  temporary_output <- tempfile("prostate_preview_", tmpdir = dirname(paths$preview))
  on.exit(unlink(temporary_output), add = TRUE)
  saveRDS(fi, temporary_output)
  if (!identical(tools::md5sum(paths$canonical), input_hash)) {
    stop("The classified FI input changed while writing the preview. Rerun the script.",
         call. = FALSE)
  }
  if (!file.rename(temporary_output, paths$preview)) {
    stop("Could not replace the prostate preview dataset.", call. = FALSE)
  }
  message("Saved ", paths$preview)
  invisible(paths$preview)
}

prostate_output_paths <- function() {
  root <- Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty")
  list(
    canonical = file.path(root, "Data", "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds"),
    preview = file.path(root, "Data", "FI_longitudinal_1986_2020_IMPUTED_Cancer_prostate_preview.rds")
  )
}

tabulate_prostate_preview <- function(study_window_only = TRUE) {
  fi <- readRDS(prostate_output_paths()$preview)
  tabulate_prostate_cases(fi, study_window_only)
}

tabulate_prostate_cases <- function(fi, study_window_only) {
  fields <- c(
    "id", "cancer_index_dateca_original", "cancer_index_icds_original",
    "cancer_index_dateca", "cancer_index_icds", "prostate_diagnosis_dateca",
    "prostate_index_date_source", "prostate_casefile_linked",
    "prostate_stage_group", "prostate_primary_treatment"
  )
  if (!all(fields %in% names(fi))) {
    stop("Run 11_classify_cancer_events.R before tabulating the reconciled FI dataset.",
         call. = FALSE)
  }

  # Count participants once. Define eligibility from the reconciled earliest
  # cancer and compare it with the original classification for the same people.
  people <- unique(fi[fields])
  stopifnot(anyDuplicated(people$id) == 0L)
  original_prostate <- !is.na(people$cancer_index_dateca_original) &
    grepl("(^|;)185(;|$)", people$cancer_index_icds_original)
  revised_prostate <- !is.na(people$cancer_index_dateca) &
    grepl("(^|;)185(;|$)", people$cancer_index_icds)
  if (study_window_only) {
    original_year <- 1900L + (people$cancer_index_dateca_original - 1L) %/% 12L
    revised_year <- 1900L + (people$cancer_index_dateca - 1L) %/% 12L
    original_prostate <- original_prostate & original_year %in% 1988:2020
    revised_prostate <- revised_prostate & revised_year %in% 1988:2020
  }

  membership <- c(
    original_prostate_cases = sum(original_prostate),
    revised_prostate_cases = sum(revised_prostate),
    enters_prostate_cohort = sum(!original_prostate & revised_prostate),
    leaves_prostate_cohort = sum(original_prostate & !revised_prostate)
  )
  print(membership)
  cases <- people[revised_prostate, , drop = FALSE]
  linked <- cases$prostate_casefile_linked
  stopifnot(nrow(cases) > 0L, !anyNA(linked))

  group_table <- function(group, levels) {
    group <- factor(group, levels = levels)
    stopifnot(!anyNA(group))
    n_all <- as.integer(table(group))
    n_linked <- as.integer(table(group[linked]))
    linked_denominator <- if (any(linked)) sum(linked) else NA_integer_
    data.frame(
      group = levels,
      n_all = n_all,
      pct_all = round(100 * n_all / nrow(cases), 1),
      n_linked = n_linked,
      pct_linked = round(100 * n_linked / linked_denominator, 1)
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

  cat("\nCasefile ID matches:", sum(linked), "\n")
  cat("\nDiagnosis date source among revised prostate index cases\n")
  print(table(
    source = cases$prostate_index_date_source,
    changed = cases$cancer_index_dateca != cases$cancer_index_dateca_original,
    useNA = "ifany"
  ))
  cat("\nClinical stage\n")
  print(stage_counts, row.names = FALSE)
  cat("\nPrimary treatment\n")
  print(treatment_counts, row.names = FALSE)
  invisible(list(membership = membership, stage = stage_counts, treatment = treatment_counts))
}

if (sys.nframe() == 0L) main()
