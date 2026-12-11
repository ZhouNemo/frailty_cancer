# =============================================================================
# Project: Frailty Trajectories Before and After Incident Cancer in the
#          Health Professionals Follow-up Study
# Script: 3.6_joint_model_individual_types.R
# Author: Nemo Zhou
# Date started: 2026-10-18
# Date last updated: 2026-12-10 (cluster paths)
# Purpose: Individual-site cancer joint longitudinal-survival analysis, using the 8.2 workflow.
# Use raw Gaussian FI, Group-by-time natural splines with four basis columns,
# internal knots at -4, 0 and 4 years from index, and the nine M2 covariates.
# Mortality is linked to current underlying FI plus its instantaneous slope.
# Retain every selected-site matched assignment before assignment-specific FI/M2
# exclusions. id identifies a participant; trajectory_id identifies a matched
# assignment. Shared person effects include a correlated intercept and attained-
# age slope. There is no uncorrelated random-effects fallback.
#
# Other active 8.2 settings are preserved: frequentist joint ML using locally
# adapted JM 1.5.2 spline-PH code, separate cancer/control baseline-hazard shapes,
# participant-clustered full-joint CR0 covariance, and the same integration and
# optimization controls. This is a working-model analysis; uncertainty does not
# establish absence of selection or point-estimate bias. Numerical checks do not
# replace quadrature and substantive fit review.
#
# Index is time zero; retain pre-index FI history. Mortality ends at death, own
# cancer for controls, or December 31, 2020, independently of last questionnaire.
# Eligible same-month deaths receive 0.5 month of analysis follow-up by the
# approved convention. Source months and FI times are unchanged. Other date and
# provenance failures stop the workflow; no check is bypassed to obtain a fit.
#
# Inputs: Data/riskset_matched_site_<site>_long.rds and its complete assignment ledger,
# the canonical cancer FI panel, and matching Gate G4/provenance/age scaling.
# Validate each site's complete matched files, Gate G4 and 2.6 status before preparation.
# Construct four-column spline/scaling metadata locally; no standalone GLME fit is needed.
# The separate 4.7 LME retains its recorded specification. Comparisons retain each saved
# boundary range, sample and profile. No other script or saved result is overwritten.
#
# Interface: HPFS_PROJECT_ROOT; JM_PROFILE=prepare (default), pilot, or full.
# Source-safe: sourcing defines functions; Rscript or main() runs the workflow.
# --site=<slug> selects one site; no argument runs lung, colorectal, prostate, bladder.
# Nemo runs pilot/full; prepare fits no models. No pilot subsampling.
# Outputs: Results/cancer/data/8.6_joint_model_individual_types/<site>/<profile>/<unique-run>/.
# Established artifact names are retained; only value_slope/ is fitted/saved.
# Each run preserves previous results. No persistent PNG files are written.
# =============================================================================
# 1. Settings ---------------------------------------------------------
project_dir <- Sys.getenv(
  "HPFS_PROJECT_ROOT",
  path.expand("~/Frailty")
)
data_dir <- file.path(project_dir, "Data")
results_dir <- file.path(project_dir, "Results", "cancer", "data")
visuals_dir <- file.path(project_dir, "Results", "cancer", "visuals")

jm_spline_df <- 4L
jm_spline_knots <- c(-4, 0, 4)
jm_alignment_model <- "M2_full_spline"
jm_primary_covars <- c("index_age_z", "base_race", "base_marital", "base_living")
jm_diet_covars <- c("base_calor", "base_sat", "base_diet_chol", "base_alco")
jm_covars <- c(jm_primary_covars, "base_pckgr", jm_diet_covars)
jm_factors <- c("base_race", "base_marital", "base_living", "base_pckgr")
jm_hazard_control <- list(basis = "bs", Bsplines_degree = 2L,
  base_hazard_segments = 9L, timescale_base_hazard = "identity", diff = 2L)
jm_admin_calendar_date <- "2020-12-31"
jm_admin_date <- (2020 - 1900) * 12 + 12

# 2. Packages -------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(readr)
library(lubridate)
library(ggplot2)
library(lme4)
library(splines)

# 3. Main workflow -------------------------------------------------------------
# Read the complete task here. The supporting functions are defined below.
# Fit each selected site separately. Site-specific failures do not stop later sites.
main <- function(args = commandArgs(trailingOnly = TRUE), profile = jm_profile()) {
  sites <- requested_sites(args)
  profile <- jm_profile(profile)
  batch_dir <- jm_new_run(file.path(project_dir, "Results", "cancer", "data",
    "8.6_joint_model_individual_types", "batch_status"), profile)
  outcomes <- list()
  for (site in sites) {
    analysis <- jm_site_settings(site)
    run_dir <- NULL
    error <- ""
    outcome <- tryCatch({
      run_dir <- jm_new_run(file.path(project_dir, "Results", "cancer", "data",
        analysis$output_root), profile)
      jm_run(project_dir, profile, analysis, run_dir)
      saved <- readRDS(file.path(run_dir, "run_status.rds"))
      if (!is.null(saved$error)) error <- saved$error
      if (identical(saved$status, "completed_with_failed_models_no_final_inference")) {
        error <- saved$model_status$value_slope$error
        if (is.null(error)) error <- saved$model_status$value_slope$status
      }
      saved$status
    }, error = function(condition) {
      error <<- conditionMessage(condition)
      if (!is.null(run_dir) && file.exists(file.path(run_dir, "run_status.rds"))) {
        readRDS(file.path(run_dir, "run_status.rds"))$status
      } else "failed_before_run"
    })
    expected <- switch(profile, prepare = "prepared_no_models_fitted",
      pilot = "pilot_completed_no_final_inference", full = "completed_pending_quadrature_and_fit_review")
    success <- identical(outcome, expected)
    outcomes[[site]] <- data.frame(site = site, cohort = analysis$cohort,
      profile = profile, status = outcome, success = success,
      run_dir = if (is.null(run_dir)) "" else run_dir, error = error)
    jm_write_csv(dplyr::bind_rows(outcomes), file.path(batch_dir, "site_run_status.csv"))
  }
  result <- dplyr::bind_rows(outcomes)
  if (any(!result$success)) stop("Joint modeling failed for: ",
    paste(result$site[!result$success], collapse = ", "),
    ". Review ", file.path(batch_dir, "site_run_status.csv"), call. = FALSE)
  message("Site runs complete. Status: ", file.path(batch_dir, "site_run_status.csv"))
  invisible(result)
}

jm_run <- function(project_dir, profile = jm_profile(), analysis, run_dir = NULL) {
  profile <- jm_profile(profile)
  if (is.null(run_dir)) {
    run_dir <- jm_new_run(file.path(project_dir, "Results", "cancer", "data", analysis$output_root), profile)
  }
  message("JM output directory: ", run_dir)
  started <- Sys.time()
  status <- list(
    profile = profile,
    alignment_model_id = jm_alignment_model,
    status = "preparing",
    started = started,
    run_dir = run_dir,
    inference = "Not available; preparation or unreviewed model output"
  )
  save_status <- function() jm_save(status, file.path(run_dir, "run_status.rds"))
  save_status()
  tryCatch(
    {
      # 3.1. Load data and check inputs
      x <- jm_validate_inputs(project_dir, analysis)
      config <- jm_configuration(x$metadata, profile, x$provenance, project_dir)
      status$convergence_policy <- config$convergence_policy
      jm_save(config, file.path(run_dir, "configuration.rds"))
      jm_save(x$provenance, file.path(run_dir, "provenance.rds"))
      jm_save(x$metadata, file.path(run_dir, "canonical_M2_alignment_metadata.rds"))
      capture.output(utils::sessionInfo(), file = file.path(run_dir, "sessionInfo.txt"))
      # 3.2. Prepare data and audit dates
      ledger <- jm_assignment_ledger(x$matched, x$assignments, analysis$cohort)
      audit <- jm_date_audit(ledger$retained, x$panel)
      jm_write_csv(ledger$all, file.path(run_dir, "assignment_selection.csv"))
      jm_write_csv(audit$records, file.path(run_dir, "date_audit.csv"))
      jm_write_csv(audit$summary, file.path(run_dir, "date_audit_summary.csv"))
      jm_write_csv(audit$overlap, file.path(run_dir, "date_issue_overlap.csv"))
      jm_write_csv(audit$m2_availability, file.path(run_dir, "M2_covariate_availability.csv"))
      jm_write_csv(
        jm_check_frequentist_clock(x$metadata),
        file.path(run_dir, "clock_basis_contract.csv")
      )
      status$assignment_policy <- "all_matched_assignments"
      status$selected_assignments <- nrow(ledger$retained)
      status$selected_participants <- dplyr::n_distinct(ledger$retained$id)
      status$assignments_with_date_issues <- sum(audit$records$any_date_issue)
      status$participants_with_date_issues <- dplyr::n_distinct(
        audit$records$id[audit$records$any_date_issue]
      )
      status$assignments_with_blocking_date_issues <- sum(audit$records$any_blocking_date_issue)
      status$participants_with_blocking_date_issues <- dplyr::n_distinct(
        audit$records$id[audit$records$any_blocking_date_issue]
      )
      status$assignments_with_half_month_followup <- sum(audit$records$followup_adjusted_half_month)
      status$participants_with_half_month_followup <- dplyr::n_distinct(
        audit$records$id[audit$records$followup_adjusted_half_month]
      )
      status$date_policy <- jm_date_policy()
      save_status()
      # The approved convention handles same-month deaths without discarding them.
      # Earlier deaths, conflicting sources and nonpositive censoring still block.
      # 3.3. Check the approved date policy and remaining date errors
      jm_require_resolved_dates()
      jm_assert(
        !any(audit$records$any_blocking_date_issue),
        "Unresolved date validation issues remain; fitting blocked."
      )
      # Exclude unusable assignments independently; another role/index for the
      # same person can still contribute usable FI. No replacement or rematching.
      # 3.4. Prepare all assignments after the date policy is resolved
      p <- jm_prepare(x$matched, x$panel, x$assignments, analysis$cohort)
      jm_write_csv(p$filter_log, file.path(run_dir, "filter_log.csv"))
      jm_write_csv(p$excluded_rows, file.path(run_dir, "excluded_longitudinal_rows.csv"))
      jm_write_csv(p$excluded_assignments, file.path(run_dir, "excluded_assignments.csv"))
      jm_write_csv(p$excluded_people, file.path(run_dir, "excluded_participants.csv"))
      balance <- jm_balance(x$matched, p, analysis$cohort)
      jm_write_csv(balance, file.path(run_dir, "cohort_balance.csv"))
      # pilot and full also prepare every assignment; no pilot subsampling.
      support <- jm_support(p$long)
      formula <- jm_formula(x$metadata)
      config$prediction_window <- support$window
      p <- jm_scale_data(p, x$metadata)
      jm_save(config, file.path(run_dir, "configuration.rds"))
      jm_save(p, file.path(run_dir, "prepared_data.rds"))
      jm_write_csv(p$long, file.path(run_dir, "longitudinal_dataset.csv"))
      jm_write_csv(p$survival, file.path(run_dir, "survival_dataset.csv"))
      jm_write_csv(support$table, file.path(run_dir, "support_by_time.csv"))
      jm_write_csv(
        jm_extrapolation(p, x$metadata),
        file.path(run_dir, "mortality_extrapolation.csv")
      )
      summary <- p$survival |>
        dplyr::group_by(Group) |>
        dplyr::summarise(
          assignments = dplyr::n(),
          participants = dplyr::n_distinct(id),
          death_contributions = sum(death_event),
          deceased_participants = dplyr::n_distinct(id[death_event == 1L]),
          cancer_censored = sum(endpoint_reason == "own_cancer"),
          cancer_death_ties = sum(cancer_death_tie),
          half_month_deaths = sum(followup_adjusted_half_month),
          median_followup = stats::median(surv_time),
          .groups = "drop"
        )
      jm_write_csv(summary, file.path(run_dir, "survival_summary.csv"))
      # People may contribute several assignments and may appear in both arms.
      status$assignments <- nrow(p$survival)
      status$participants <- dplyr::n_distinct(p$survival$id)
      status$death_contributions <- sum(p$survival$death_event)
      status$deceased_participants <- dplyr::n_distinct(
        p$survival$id[p$survival$death_event == 1L]
      )
      status$observations <- nrow(p$long)
      rm(x)
      if (profile == "prepare") {
        status$status <- "prepared_no_models_fitted"
        status$completed <- Sys.time()
        save_status()
        message("Preparation complete; no models fitted. ", run_dir)
        return(invisible(run_dir))
      }
      # Nemo explicitly runs the frequentist profiles. All assignments remain;
      # a person-clustered sandwich covers the complete joint estimate.
      jm_require_frequentist_backend()
      status$status <- "fitting_components"
      status$estimation_framework <- "frequentist_joint_ML"
      status$uncertainty_method <- "person_clustered_sandwich_CR0"
      save_status()
      components <- jm_fit_components(p, formula, run_dir)
      design <- jm_design(p, formula, support)
      jm_save(design, file.path(run_dir, "comparison_design.rds"))
      # Future 4.7 REML LME fits share the internal knots; saved fits retain their metadata.
      # The ML component initializes this df-4 joint fit; it is not a comparator.
      nm <- "value_slope"
      subdir <- file.path(run_dir, nm)
      dir.create(subdir)
      result <- tryCatch({
        fit <- jm_fit_frequentist(components, p, formula, config, nm)
        jm_save(fit, file.path(subdir, "joint_model.rds"))
        jm_save(fit[c("control", "convergence_policy", "baseline_hazard", "assignment_mapping", "software", "coefficient_scale")],
          file.path(subdir, "realized_specification.rds"))
        diagnostics <- jm_frequentist_diagnostics(fit)
        jm_write_csv(diagnostics, file.path(subdir, "optimization_diagnostics.csv"))
        jm_save(fit$uncertainty, file.path(subdir, "person_clustered_covariance.rds"))
        jm_write_csv(data.frame(warning = as.character(fit$warnings)),
          file.path(subdir, "joint_warnings.csv"))
        passed <- jm_frequentist_release_eligible(diagnostics)
        inference_status <- if (profile == "pilot") "NON_INFERENTIAL_PILOT" else
          if (passed) "numerical_checks_passed_pending_quadrature_and_fit_review" else "failed_numerical_checks"
        if (passed && profile == "full") {
          sums <- jm_frequentist_summaries(fit, design)
          sums$inference_status <- inference_status
          jm_save(sums, file.path(subdir, "frequentist_summaries.rds"))
          for (q in c("curves", "theta", "associations", "group_mortality_hr", "baseline_hazards")) {
            table <- sums[[q]]
            table$inference_status <- rep(inference_status, nrow(table))
            table$interval_type <- rep("pointwise person-clustered sandwich confidence interval", nrow(table))
            jm_write_csv(table, file.path(subdir, paste0("joint_", q, ".csv")))
          }
        }
        result <- list(status = inference_status, numerical_checks_passed = passed,
          estimation_framework = "frequentist_joint_ML", uncertainty_method = "person_clustered_sandwich_CR0",
          convergence_policy = config$convergence_policy, warnings = fit$warnings,
          error = fit$uncertainty$error)
        jm_save(result, file.path(subdir, "status.rds"))
        result
      }, error = function(e) {
        result <- list(status = "failed_no_final_inference", error = conditionMessage(e))
        jm_save(result, file.path(subdir, "status.rds"))
        result
      })
      status$model_status <- list(value_slope = result)
      status$status <- if (isTRUE(result$numerical_checks_passed)) {
        if (profile == "pilot") "pilot_completed_no_final_inference" else "completed_pending_quadrature_and_fit_review"
      } else {
        "completed_with_failed_models_no_final_inference"
      }
      status$completed <- Sys.time()
      status$inference <- "Working-model person-clustered confidence intervals require numerical, quadrature and substantive fit review; no demonstrated correction of selection or point-estimate bias."
      save_status()
      message("Run saved: ", run_dir, ". Review optimization, quadrature and substantive fit before interpretation.")
      invisible(run_dir)
    },
    error = function(e) {
      if (!is.null(e$audit)) jm_write_csv(e$audit, file.path(run_dir, paste0(e$audit_name, ".csv")))
      status$status <- if (inherits(e, "jm_date_policy_error")) {
        "blocked_date_policy"
      } else {
        "failed_no_final_inference"
      }
      status$error <- conditionMessage(e)
      status$completed <- Sys.time()
      # This handler has its own frame; save the updated local status directly.
      jm_save(status, file.path(run_dir, "run_status.rds"))
      writeLines(conditionMessage(e), file.path(run_dir, "failure.txt"))
      stop(conditionMessage(e), "\nSaved diagnostics: ", run_dir, call. = FALSE)
    }
  )
}

# 4. Supporting functions ------------------------------------------------------
requested_sites <- function(args = character()) {
  sites <- c("lung", "colorectal", "prostate", "bladder")
  if (!length(args)) return(sites)
  if (length(args) != 1L || !grepl("^--site=", args[[1]])) {
    stop("Usage: Rscript Code/3_joint_modeling/3.6_joint_model_individual_types.R [--site=lung|colorectal|prostate|bladder]", call. = FALSE)
  }
  site <- sub("^--site=", "", args[[1]])
  if (!site %in% sites) stop("Unknown or excluded site: ", site,
    "; choose lung, colorectal, prostate or bladder.", call. = FALSE)
  site
}

jm_site_settings <- function(site) {
  labels <- c(lung = "Lung/Trachea/Bronchus Cancer Cohort",
    colorectal = "Colorectal/Anal Cancer Cohort", prostate = "Prostate Cancer Cohort",
    bladder = "Bladder Cancer Cohort")
  codes <- list(lung = 162L, colorectal = c(153L, 154L), prostate = 185L, bladder = 188L)
  jm_assert(length(site) == 1L && site %in% names(labels), "Unknown or excluded individual cancer site.")
  list(site = site, cohort = unname(labels[[site]]), icd_codes = codes[[site]],
    analysis_id = paste0("8.6_joint_model_", site),
    specification_id = paste0("8.6_", site, "_fixed_knots_v1"),
    output_root = file.path("8.6_joint_model_individual_types", site))
}

hpfs_source_fingerprint <- function(workflow, root = project_dir) {
  manifest <- hpfs_source_manifest(workflow, root)
  path <- tempfile()
  on.exit(unlink(path))
  writeLines(paste(names(manifest), manifest, sep = "="), path, useBytes = TRUE)
  unname(tools::md5sum(path))
}

jm_validate_site_matching <- function(project_dir, analysis, metadata, paths, hashes) {
  status_path <- paths[["site_status"]]
  jm_assert(file.exists(status_path), "2.6 matching status is missing.")
  status <- utils::read.csv(status_path, stringsAsFactors = FALSE)
  row <- status[status$site == analysis$site, , drop = FALSE]
  jm_assert(nrow(row) == 1L && identical(row$status[[1]], "matched"),
    "Selected site has no successful current 2.6 matching run.")
  builder <- file.path(project_dir, "Code", "2_matching", "2_6_create_riskset_individual_types.R")
  builder_md5 <- unname(tools::md5sum(builder))
  matching_md5 <- hpfs_source_fingerprint("matching", project_dir)
  # Match 4.7's complete matching-source fingerprint, not a single file hash.
  jm_assert(identical(row$input_md5[[1]], unname(hashes[["panel"]])) &&
    identical(row$builder_md5[[1]], builder_md5) &&
    identical(row$output_md5[[1]], unname(hashes[["matched"]])) &&
    identical(row$matching_engine_md5[[1]], matching_md5), "Site matching status is stale.")
  jm_assert(identical(metadata$site, analysis$site) &&
    identical(as.integer(metadata$site_icds), analysis$icd_codes) &&
    identical(metadata$site_label, analysis$cohort) &&
    identical(metadata$case_definition, "canonical earliest dated cancer ICDs only") &&
    identical(metadata$tie_policy, "include in each applicable site cohort") &&
    identical(metadata$builder_md5, builder_md5) &&
    identical(metadata$matching_engine_md5, matching_md5), "Site definition or source provenance mismatch.")
  invisible(TRUE)
}


# Missing is an upstream descriptive category, not an observed covariate value.
.model_covariate_policy <- "model_specific_complete_cases_NA_and_Missing_v1"
normalize_model_covariates <- function(data) {
  categorical_covariates <- c("base_race", "base_marital", "base_living", "base_pckgr")
  for (column in intersect(categorical_covariates, names(data))) {
    missing_category <- !is.na(data[[column]]) & as.character(data[[column]]) == "Missing"
    data[[column]][missing_category] <- NA
  }
  # Keep valid factor ordering. Each model drops unused levels after filtering.
  data
}

hpfs_project_root <- function(root = Sys.getenv(
                                "HPFS_PROJECT_ROOT",
                                if (exists("project_dir", inherits = TRUE)) get("project_dir", inherits = TRUE) else getwd()
                              )) {
  root <- normalizePath(root, mustWork = TRUE)
  if (!file.exists(file.path(root, "Code", "2_matching", "2_5_create_riskset_overall.R"))) {
    stop("Not an HPFS project root: ", root, call. = FALSE)
  }
  root
}

hpfs_source_manifest <- function(workflow, root = project_dir) {
  directories <- switch(workflow,
    matching = c("Code/2_matching"),
    glme = c("Code/2_matching", "Code/4_glme"),
    joint_modeling = c("Code/2_matching", "Code/3_joint_modeling"),
    data_preparation = c("Code/1_data_preparation"),
    stop("Unknown workflow: ", workflow, call. = FALSE))
  paths <- sort(unique(c(unlist(lapply(directories, function(directory)
    sub(
      paste0(root, "/"),
      "",
      list.files(file.path(root, directory), pattern = "\\.R$", full.names = TRUE),
      fixed = TRUE
    ))))))
  setNames(unname(tools::md5sum(file.path(root, paths))), paths)
}

# Changing even a comment changes a script fingerprint. Compare saved hashes as recorded;
# never replace historical hashes.
hpfs_validate_source_manifest <- function(manifest, root = project_dir) {
  if (is.null(manifest)) return(invisible("historical_source_manifest_not_recorded"))
  if (!length(manifest) || is.null(names(manifest)) || anyDuplicated(names(manifest)))
    stop("Invalid source manifest.", call. = FALSE)
  actual <- unname(tools::md5sum(file.path(root, names(manifest))))
  if (anyNA(actual) || !identical(actual, unname(as.character(manifest))))
    stop(
      "Saved artifacts use different complete generating scripts; Nemo must rerun the generating workflow. Historical provenance was preserved.",
      call. = FALSE
    )
  invisible("validated")
}

matching_assignment_path <- function(matched_path) {
  if (!grepl("_long[.]rds$", matched_path))
    stop("Expected a primary *_long.rds path for assignment provenance.", call. = FALSE)
  sub("_long[.]rds$", "_assignments.rds", matched_path)
}

assert_matching_metadata <- function(metadata, matched_path) {
  valid <- identical(metadata$eligibility_version, "no_fi_requirement_v1") &&
    identical(metadata$fi_requirement, "none") &&
    identical(metadata$cohort_entry_rule, "first_participated_analytic_cycle_return") &&
    identical(metadata$control_entry_on_or_before_index, TRUE)
  if (!valid) stop("Matched cohort uses legacy or incompatible eligibility; require no_fi_requirement_v1. ",
    "Nemo must run: Rscript ", "Code/2_matching/2_6_create_riskset_individual_types.R", call. = FALSE)
  invisible(TRUE)
}

validate_assignment_provenance <- function(metadata, matched_path) {
  path <- matching_assignment_path(matched_path)
  if (!file.exists(path)) stop("Assignment ledger missing. Nemo must run: Rscript ",
    "Code/2_matching/2_6_create_riskset_individual_types.R", call. = FALSE)
  expected <- unname(as.character(metadata$assignment_md5))
  observed <- unname(tools::md5sum(path))
  if (length(expected) != 1L || is.na(expected) || !identical(expected, observed))
    stop("Assignment ledger hash does not match matching provenance. Nemo must run: Rscript ",
      "Code/2_matching/2_6_create_riskset_individual_types.R", call. = FALSE)
  list(assignment_path = path, assignment_md5 = observed)
}

assert_assignment_rows <- function(data, label = "Matched input") {
  required <- c("eligibility_version", "trajectory_id", "first_return", "index_date")
  if (!all(required %in% names(data)))
    stop(
      label,
      " predates no-FI eligibility. Rebuild matching and regenerate this artifact.",
      call. = FALSE
    )
  valid <- data$eligibility_version == "no_fi_requirement_v1" &
    is.finite(data$first_return) & is.finite(data$index_date) &
    data$first_return <= data$index_date
  if (!all(valid %in% TRUE)) stop(label, " fails cohort-entry/version checks.", call. = FALSE)
  invisible(TRUE)
}


# This convention is a recorded analysis decision, not an observed exact date.
# It has no environment/CLI override. Keep the policy gate for future revisions.
jm_date_policy <- function() list(
  status = "resolved",
  policy_id = "same_month_death_half_month_v1",
  approved_by = "Nemo Zhou",
  approved_date = "2026-10-13",
  same_month_death_followup_months = 0.5,
  within_month_ordering = "Assume death follows assigned index for same-month deaths; not source-verified",
  longitudinal_clock = "Original month-coded index-relative FI times unchanged",
  date_precision = "month",
  administrative_endpoint_status = "resolved_by_Nemo_2026-10-02",
  administrative_endpoint = jm_admin_calendar_date,
  administrative_endpoint_month = jm_admin_date,
  mortality_coverage = "Nemo reports ascertainment through 2025; source cutoff not independently verified",
  decision = "Assign eligible same-month deaths 0.5 month of analysis follow-up; preserve source months, FI clock and December 31, 2020 cutoff; other date errors still block",
  exact_day_availability = "Not verified on the inaccessible HPFS source server"
)
jm_require_resolved_dates <- function() {
  policy <- jm_date_policy()
  if (!identical(policy$status, "resolved") ||
      !identical(policy$policy_id, "same_month_death_half_month_v1") ||
      !identical(policy$same_month_death_followup_months, 0.5)) stop(structure(
    list(
      message = "Fitting blocked: the approved 0.5-month same-month death policy is missing or inconsistent. Review saved date audits; source dates and cases are preserved.",
      call = NULL
    ),
    class = c("jm_date_policy_error", "error", "condition")
  ))
  invisible(TRUE)
}


jm_assert <- function(ok, message, audit = NULL, audit_name = "validation_failures") {
  if (!isTRUE(ok)) stop(structure(
    list(message = message, call = NULL,
      audit = audit, audit_name = audit_name),
    class = c("jm_validation_error", "error", "condition")
  ))
}
jm_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))
jm_profile <- function(x = Sys.getenv("JM_PROFILE", "prepare")) {
  jm_assert(length(x) == 1L && x %in% c("prepare", "pilot", "full"),
    "JM_PROFILE must be exactly prepare, pilot, or full.")
  x
}
jm_write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")
jm_save <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp)
  jm_assert(file.rename(tmp, path), paste("Could not commit checkpoint:", path))
}
jm_new_run <- function(root, profile) {
  profile <- jm_profile(profile)
  parent <- file.path(root, profile)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  run <- tempfile(paste0(format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC"), "_"), parent)
  jm_assert(dir.create(run), "Could not create an isolated JM run directory.")
  normalizePath(run)
}
jm_need <- function(data, columns, label) {
  miss <- setdiff(columns, names(data))
  jm_assert(!length(miss), paste(label, "is missing:", paste(miss, collapse = ", ")))
}

# Strict per-participant/assignment consistency, allowing repeated missing dates.
jm_consistent <- function(data, keys, columns, label) {
  bad <- data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(columns),
      ~ dplyr::n_distinct(.x, na.rm = TRUE)), .groups = "drop")
  invalid <- rowSums(as.matrix(bad[columns]) > 1L) > 0
  jm_assert(!any(invalid), paste("Conflicting", label, "within identifier."), bad[invalid, ])
}

jm_validate_inputs <- function(project_dir, analysis) {
  data_dir <- file.path(project_dir, "Data")
  result_dir <- file.path(project_dir, "Results", "cancer", "data")
  stem <- paste0("riskset_matched_site_", analysis$site, "_long")
  paths <- c(
    matched = file.path(data_dir, paste0(stem, ".rds")),
    assignments = file.path(data_dir, paste0("riskset_matched_site_", analysis$site, "_assignments.rds")),
    panel = file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds"),
    gate = file.path(result_dir, "matching_diagnostics", paste0(stem, "_gate_g4.csv")),
    matching = file.path(result_dir, "matching_diagnostics", paste0(stem, "_run_metadata.rds")),
    age_scaling = file.path(result_dir, "matching_diagnostics", paste0(stem, "_scaling_metadata.rds")),
    site_status = file.path(result_dir, "matching_diagnostics", "2.6_individual_type_run_status.csv")
  )
  jm_assert(all(file.exists(paths)),
    paste("Missing prerequisite:", paste(paths[!file.exists(paths)], collapse = ", ")))
  hashes <- stats::setNames(as.character(tools::md5sum(paths)), names(paths))
  gate <- utils::read.csv(paths[["gate"]])
  jm_need(gate, "gate_pass", "Gate G4")
  jm_assert(nrow(gate) > 0 && all(as.logical(gate$gate_pass) %in% TRUE), "Matching Gate G4 failed.")
  matching <- readRDS(paths[["matching"]])
  assert_matching_metadata(matching, paths[["matched"]])
  validate_assignment_provenance(matching, paths[["matched"]])
  hpfs_validate_source_manifest(matching$source_manifest, project_dir)
  jm_assert(identical(unname(hashes[["matched"]]), unname(matching$output_md5)),
    "Matched input hash differs from Gate G4 provenance; Nemo must rebuild 2_6.")
  jm_assert(identical(unname(hashes[["panel"]]), unname(matching$input_md5)),
    "Canonical panel differs from matching source hash; Nemo must reconcile/rebuild 2_6.",
    data.frame(source = paths[["panel"]], expected_md5 = matching$input_md5,
      observed_md5 = hashes[["panel"]]), "source_hash_mismatch")

  jm_validate_site_matching(project_dir, analysis, matching, paths, hashes)
  # Validate the selected site's original matched file and complete ledger.
  matched <- readRDS(paths[["matched"]])
  assignments <- readRDS(paths[["assignments"]])
  panel <- readRDS(paths[["panel"]])
  age_scaling <- readRDS(paths[["age_scaling"]])
  assert_assignment_rows(assignments, "JM assignment ledger")
  jm_need(matched, c("id", "Cohort", "Group", "role", "match_set", "cycle", "index_date",
    "index_age", "age_at_cycle", "worked_rtmnyr", "Age_Centered", "fi_score_nocancer",
    "cancer_dateca", "post_own_cancer", jm_covars), "Matched data")
  jm_need(assignments, c("Cohort", "trajectory_id", "index_age", jm_covars), "Assignment ledger")
  jm_need(panel, c("id", "dtdth"), "Panel")
  expected_cycles <- c("88", "92", "96", "00", "04", "08", "12", "16", "20")
  jm_assert(setequal(as.character(matching$target_cycles), expected_cycles) &&
    all(as.character(matched$cycle) %in% expected_cycles),
    "Matched input does not use the active four-year analytic cycles.")
  jm_need(age_scaling, c("index_age_mean", "index_age_sd"), "Index-age scaling")
  jm_assert(nrow(age_scaling) == 1L && is.finite(age_scaling$index_age_mean) &&
    is.finite(age_scaling$index_age_sd) && age_scaling$index_age_sd > 0,
    "Invalid index-age scaling artifact.")
  for (data in list(matched, assignments)) {
    error <- abs(jm_numeric(data$index_age_z) -
      (jm_numeric(data$index_age) - age_scaling$index_age_mean) / age_scaling$index_age_sd)
    jm_assert(length(error) > 0 && all(is.finite(error)) && max(error) < 1e-8,
      "Upstream index-age scaling is inconsistent.")
  }
  selected <- jm_select_cohort(matched, assignments, analysis$cohort)
  metadata <- jm_build_metadata(selected$matched, hashes, analysis)
  list(matched = selected$matched, assignments = selected$assignments, panel = panel,
    metadata = metadata, provenance = list(paths = paths, hashes = hashes,
      missing_covariate_policy = .model_covariate_policy, matching = matching,
      age_scaling = age_scaling,
      spline_validation = "8.6 fixed internal knots; selected-site primary reference boundaries and M2 complete-case scaling"))
}

jm_select_cohort <- function(matched, assignments, cohort) {
  jm_need(matched, "Cohort", "Matched data")
  jm_need(assignments, "Cohort", "Assignment ledger")
  cohorts <- cohort
  jm_assert(!anyNA(matched$Cohort) && !anyNA(assignments$Cohort) &&
    all(as.character(matched$Cohort) %in% cohorts) &&
    all(as.character(assignments$Cohort) %in% cohorts), "Unexpected site cohort labels.")
  matched <- droplevels(as.data.frame(matched[as.character(matched$Cohort) == cohort, ]))
  assignments <- droplevels(as.data.frame(assignments[as.character(assignments$Cohort) == cohort, ]))
  jm_assert(nrow(matched) > 0 && nrow(assignments) > 0, "Selected site cohort is missing.")
  list(matched = matched, assignments = assignments)
}

jm_build_metadata <- function(matched, hashes, analysis) {
  cohort <- analysis$cohort
  # Use the same primary-covariate reference-frame rule and internal knots as 8.1.
  # Estimate the selected-site boundary range and scaling here; do not pool cohorts.
  matched <- normalize_model_covariates(as.data.frame(matched))
  jm_need(matched, c("Cohort", "id", "Age_Centered", "fi_score_nocancer", "post_own_cancer",
    jm_covars), "High-burden spline reference data")
  jm_assert(all(as.character(matched$Cohort) == cohort), "Invalid spline reference cohort.")
  jm_assert(is.logical(matched$post_own_cancer) && !anyNA(matched$post_own_cancer),
    "post_own_cancer must be a complete logical flag.")
  primary <- matched[!matched$post_own_cancer & stats::complete.cases(
    matched[c("Age_Centered", "fi_score_nocancer", jm_primary_covars)]), ]
  time <- jm_numeric(primary$Age_Centered)
  jm_assert(length(time) > 1 && all(is.finite(time)), "No finite primary spline reference frame.")
  boundary <- range(time)
  jm_assert(all(diff(c(boundary[1], jm_spline_knots, boundary[2])) > 0),
    "Primary reference boundaries must contain the internal knots -4, 0 and 4.")
  complete <- primary[stats::complete.cases(primary[jm_covars]), ]
  jm_assert(nrow(complete) > 1 && all(vapply(complete[jm_diet_covars], is.numeric, logical(1))),
    "Invalid selected-site M2 complete-case scaling frame.")
  basis <- splines::ns(jm_numeric(complete$Age_Centered), knots = jm_spline_knots,
    Boundary.knots = boundary, intercept = FALSE)
  colnames(basis) <- paste0("S", seq_len(jm_spline_df))
  values <- cbind(as.data.frame(unclass(basis)), complete[jm_diet_covars])
  jm_assert(all(is.finite(as.matrix(values))), "Nonfinite M2 spline/dietary scaling values.")
  metadata <- list(
    schema_version = 1L, specification_id = analysis$specification_id, site = analysis$site, analysis_id = analysis$analysis_id,
    generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
    cohort = cohort, outcome = "fi_score_nocancer",
    missing_covariate_policy = .model_covariate_policy,
    input_md5 = unname(hashes[["matched"]]), assignment_md5 = unname(hashes[["assignments"]]),
    spline_reference_model_id = paste0(analysis$analysis_id, "_primary_covariate_reference"),
    spline_df = jm_spline_df, knots = jm_spline_knots, boundary_knots = boundary,
    spline_intercept = FALSE, primary_covariates = jm_primary_covars,
    random_clock = "attained_age", random_time_center = 60, random_time_scale = 4,
    n_obs = nrow(primary), n_id = dplyr::n_distinct(primary$id), n_M2_scaling_obs = nrow(complete),
    model_specification = list(M2_full_spline = list(covars = jm_covars,
      basis_key = "adjusted_spline", time_structure = "natural spline", spline_df = jm_spline_df,
      random = "(1 + .random_time | id)", matching_set_random = FALSE)),
    model_scaling = list(M2_full_spline = data.frame(column = names(values),
      center = colMeans(values), scale = vapply(values, stats::sd, numeric(1)), row.names = NULL))
  )
  jm_validate_metadata(metadata)
  metadata
}

jm_validate_covariate_policy <- function(metadata) {
  jm_assert(identical(metadata$missing_covariate_policy, .model_covariate_policy),
    "8.6 metadata uses an incompatible missing-covariate policy; prepare a new run.")
  invisible(TRUE)
}

jm_validate_metadata <- function(m) {
  analysis <- jm_site_settings(m$site)
  jm_validate_covariate_policy(m)
  spec <- m$model_specification[[jm_alignment_model]]
  jm_assert(identical(m$schema_version, 1L) &&
    identical(m$specification_id, analysis$specification_id) && identical(m$analysis_id, analysis$analysis_id) &&
    identical(m$cohort, analysis$cohort) && identical(m$outcome, "fi_score_nocancer") &&
    identical(m$spline_df, jm_spline_df) && identical(m$knots, jm_spline_knots) &&
    identical(m$spline_intercept, FALSE) &&
    identical(m$primary_covariates, jm_primary_covars) && identical(spec$covars, jm_covars) &&
    identical(spec$basis_key, "adjusted_spline") && identical(spec$time_structure, "natural spline") &&
    identical(spec$spline_df, jm_spline_df) && identical(spec$random, "(1 + .random_time | id)") &&
    identical(spec$matching_set_random, FALSE) && identical(m$random_clock, "attained_age") &&
    m$random_time_center == 60 && m$random_time_scale == 4,
    "Metadata does not describe the 8.6 selected-site df-4/attained-age specification.")
  jm_assert(length(m$boundary_knots) == 2L && all(is.finite(m$boundary_knots)) &&
    all(diff(c(m$boundary_knots[1], m$knots, m$boundary_knots[2])) > 0),
    "Invalid selected-site spline boundaries.")
  scaling <- m$model_scaling[[jm_alignment_model]]
  jm_need(scaling, c("column", "center", "scale"), "M2 scaling")
  jm_assert(identical(scaling$column, c(paste0("S", seq_len(jm_spline_df)), jm_diet_covars)) &&
    all(is.finite(scaling$center)) && all(is.finite(scaling$scale) & scaling$scale > 0),
    "Invalid four-column M2 spline/dietary scaling.")
  invisible(TRUE)
}

jm_assignment_ledger <- function(d, assignments, cohort) {
  # Normalize both copies before checking baseline agreement and completeness.
  d <- normalize_model_covariates(as.data.frame(d))
  for (v in c("id", "Cohort", "role", "Group", "match_set", "cycle")) d[[v]] <- as.character(d[[v]])
  jm_assert(
    !anyNA(d[c("id", "Cohort", "role", "Group", "match_set", "cycle")]),
    "Missing assignment identifiers."
  )
  jm_assert(
    all(d$Cohort == cohort),
    "Unexpected cohort in selected-site matched input."
  )
  jm_assert(all(d$role %in% c("Case", "Control")) &&
    all(d$Group == ifelse(d$role == "Case", "Cancer Case", "Control")), "Group/role mismatch.")
  d$trajectory_id <- paste(d$Cohort, d$match_set, d$id, d$role, sep = "__")
  jm_assert(
    !anyDuplicated(paste(d$trajectory_id, d$cycle)),
    "Duplicate assignment-cycle observations."
  )
  numeric_cols <- intersect(
    c("index_date", "index_age", "worked_rtmnyr", "Age_Centered",
      "fi_score_nocancer", "index_age_z", "age_at_cycle", "cancer_dateca", jm_diet_covars),
    names(d)
  )
  for (v in numeric_cols) {
    value <- jm_numeric(d[[v]])
    jm_assert(!any(!is.na(d[[v]]) & is.na(value)), paste("Unparseable numeric/date field:", v))
    d[[v]] <- value
  }
  jm_assert(all(is.finite(d$index_date)), "Missing or invalid index date.")
  jm_consistent(d, "id", "cancer_dateca", "cancer dates")
  jm_consistent(
    d,
    "trajectory_id",
    c("index_date", "index_age", jm_covars),
    "assignment fields"
  )
  # Include NA in the distinct count for fields that must be invariant, so a
  # partly missing baseline covariate cannot create multiple survival records.
  fields <- c("trajectory_id", "id", "Cohort", "Group", "role", "match_set",
    "index_date", "index_age", "cancer_dateca", jm_covars)
  observed_assignments <- unique(d[fields])
  jm_assert(!anyDuplicated(observed_assignments$trajectory_id),
    "Assignment has partially missing/inconsistent baseline fields.")
  a <- normalize_model_covariates(as.data.frame(assignments))
  jm_need(a, fields, "Complete assignment ledger")
  for (v in c("trajectory_id", "id", "Cohort", "Group", "role", "match_set")) a[[v]] <- as.character(a[[v]])
  jm_assert(!anyNA(a[c("trajectory_id", "id", "Cohort", "Group", "role", "match_set")]) &&
    !anyDuplicated(a$trajectory_id), "Invalid complete assignment ledger keys.")
  jm_assert(all(a$Cohort == cohort) &&
    all(a$role %in% c("Case", "Control")) &&
    all(a$Group == ifelse(a$role == "Case", "Cancer Case", "Control")),
  "Invalid assignment ledger cohort or role.")
  for (v in c("index_date", "index_age", "index_age_z", "cancer_dateca", jm_diet_covars)) {
    value <- jm_numeric(a[[v]])
    jm_assert(!any(!is.na(a[[v]]) & is.na(value)), paste("Unparseable ledger field:", v))
    a[[v]] <- value
  }
  jm_assert(
    all(is.finite(a$index_date)) && all(is.finite(a$index_age)),
    "Invalid ledger index date/age."
  )
  jm_consistent(a, "id", "cancer_dateca", "ledger cancer dates")
  a <- a[unique(c(fields, grep("^base_", names(a), value = TRUE)))]
  jm_assert(nrow(dplyr::anti_join(observed_assignments, a, by = fields)) == 0,
    "Observed assignments disagree with complete assignment ledger.")
  jm_assert(identical(a$trajectory_id,
    paste(a$Cohort, a$match_set, a$id, a$role, sep = "__")),
    "Assignment ledger keys disagree with cohort, set, person and role.")
  # A participant can serve as a control repeatedly and before developing cancer.
  # Keep every ledger assignment, including assignments with no observed FI.
  a <- a[order(a$id, a$index_date, jm_numeric(a$match_set),
    a$match_set, a$role, na.last = TRUE), ]
  rownames(a) <- NULL
  # Compatibility field/file: selected now means retained from the source ledger.
  a$selected <- TRUE
  list(long = d, all = a, retained = a)
}

# Audit all matched assignments before FI/M2 exclusions. Conflicts are retained
# as flags rather than resolved by selecting an arbitrary death date.
jm_date_audit <- function(retained, panel, admin_date = jm_admin_date) {
  retained <- normalize_model_covariates(retained)
  jm_need(panel, c("id", "dtdth"), "Death-source panel")
  raw <- data.frame(id = as.character(panel$id), original = as.character(panel$dtdth),
    value = jm_numeric(panel$dtdth))
  raw$invalid <- !is.na(raw$original) & (!is.finite(raw$value) | raw$value <= 0)
  death <- raw |> dplyr::group_by(id) |> dplyr::summarise(
    source_present = TRUE,
    invalid_death_source = any(invalid),
    n_death_dates = dplyr::n_distinct(value[is.finite(value) & value > 0]),
    death_values = paste(sort(unique(value[is.finite(value) & value > 0])), collapse = ";"),
    dtdth = if (n_death_dates == 1) unique(value[is.finite(value) &
      value > 0])[1] else NA_real_,
    .groups = "drop"
  )
  s <- as.data.frame(dplyr::left_join(retained, death, by = "id"))
  s$missing_death_source <- is.na(s$source_present)
  s$invalid_death_source[is.na(s$invalid_death_source)] <- FALSE
  s$conflicting_death_dates <- !is.na(s$n_death_dates) & s$n_death_dates > 1
  s$same_month_death <- !is.na(s$dtdth) & s$dtdth == s$index_date
  s$death_before_index <- !is.na(s$dtdth) & s$dtdth < s$index_date
  s$index_on_after_admin <- s$index_date >= admin_date
  cancer_end <- ifelse(s$role == "Control" & !is.na(s$cancer_dateca), s$cancer_dateca, Inf)
  s$nonpositive_followup <- pmin(admin_date, cancer_end, ifelse(is.na(s$dtdth), Inf, s$dtdth)) <= s$index_date
  s$control_cancer_at_before_index <- s$role == "Control" &
    !is.na(s$cancer_dateca) &
    s$cancer_dateca <= s$index_date
  s$case_index_mismatch <- s$role == "Case" &
    (is.na(s$cancer_dateca) |
      s$cancer_dateca != s$index_date)
  # Record the raw month subtraction and the approved analysis duration together.
  # Source errors remain blocking even when a provisional endpoint is calculable.
  s <- jm_endpoint_dates(s, admin_date)
  s$nonpositive_analysis_followup <- !is.finite(s$surv_time) | s$surv_time <= 0
  s$m2_complete_covariates <- stats::complete.cases(s[jm_covars]) &
    apply(s[c("index_age_z", jm_diet_covars)], 1, function(z) all(is.finite(z)))
  flags <- c("same_month_death", "death_before_index", "conflicting_death_dates",
    "invalid_death_source", "missing_death_source", "index_on_after_admin",
    "nonpositive_followup", "control_cancer_at_before_index", "case_index_mismatch")
  s$n_date_issues <- rowSums(s[flags])
  s$any_date_issue <- s$n_date_issues > 0
  blocking_flags <- c("death_before_index", "conflicting_death_dates",
    "invalid_death_source", "missing_death_source", "index_on_after_admin",
    "nonpositive_analysis_followup", "control_cancer_at_before_index", "case_index_mismatch")
  s$n_blocking_date_issues <- rowSums(s[blocking_flags])
  s$any_blocking_date_issue <- s$n_blocking_date_issues > 0
  summary <- dplyr::bind_rows(lapply(
    c(flags, "followup_adjusted_half_month", "nonpositive_analysis_followup",
      "any_date_issue", "any_blocking_date_issue"),
    function(flag)
      s |> dplyr::group_by(Group) |> dplyr::summarise(
        issue = flag,
        count_unit = "matched_assignments",
        affected = sum(.data[[flag]]),
        denominator = dplyr::n(),
        affected_participants = dplyr::n_distinct(id[.data[[flag]]]),
        participant_denominator = dplyr::n_distinct(id),
        affected_with_complete_M2 = sum(.data[[flag]] &
          m2_complete_covariates),
        .groups = "drop"
      )
  ))
  availability <- dplyr::bind_rows(lapply(
    jm_covars,
    function(v)
      s |> dplyr::group_by(Group) |> dplyr::summarise(
        variable = v,
        missing_or_nonfinite = sum(if (is.numeric(.data[[v]])) !is.finite(.data[[v]]) else is.na(.data[[v]])),
        denominator = dplyr::n(),
        count_unit = "matched_assignments",
        participant_denominator = dplyr::n_distinct(id),
        .groups = "drop"
      )
  ))
  overlap <- s |> dplyr::group_by(
    Group,
    same_month_death,
    followup_adjusted_half_month,
    any_blocking_date_issue,
    index_on_after_admin,
    m2_complete_covariates
  ) |>
    dplyr::summarise(assignments = dplyr::n(),
      participants = dplyr::n_distinct(id), .groups = "drop")
  list(
    records = s,
    summary = summary,
    overlap = overlap,
    m2_availability = availability,
    flags = flags,
    blocking_flags = blocking_flags
  )
}

jm_deaths <- function(panel) {
  d <- data.frame(id = as.character(panel$id), dtdth = jm_numeric(panel$dtdth))
  jm_assert(!any(!is.na(panel$dtdth) & is.na(d$dtdth)), "Unparseable death date.")
  jm_assert(
    !anyNA(d$id) && all(is.na(d$dtdth) | (is.finite(d$dtdth) & d$dtdth > 0)),
    "Invalid death date/participant identifier."
  )
  jm_consistent(d, "id", "dtdth", "death dates")
  d |>
    dplyr::group_by(id) |>
    dplyr::summarise(
      dtdth = if (all(is.na(dtdth))) NA_real_ else unique(dtdth[!is.na(dtdth)])[1],
      .groups = "drop"
    )
}

# Calculate endpoints identically for the pre-exclusion audit and survival data.
# Month-resolution source fields are retained; only the analysis endpoint changes.
jm_endpoint_dates <- function(s, admin_date = jm_admin_date) {
  cancer_end <- ifelse(s$role == "Control" & !is.na(s$cancer_dateca), s$cancer_dateca, Inf)
  s$censor_date <- pmin(admin_date, cancer_end)
  s$cancer_death_tie <- is.finite(cancer_end) & !is.na(s$dtdth) &
    s$dtdth == cancer_end & cancer_end <= admin_date
  # Death on the administrative endpoint is an event; cancer-date ties censor.
  s$death_event <- as.integer(!is.na(s$dtdth) & s$dtdth <= admin_date & s$dtdth < cancer_end)
  s$same_month_death <- !is.na(s$dtdth) & s$dtdth == s$index_date
  s$followup_adjusted_half_month <- s$same_month_death & s$death_event == 1L &
    s$index_date < s$censor_date
  s$followup_adjustment_months <- ifelse(s$followup_adjusted_half_month,
    jm_date_policy()$same_month_death_followup_months, 0)
  s$surv_end_date_recorded <- ifelse(s$death_event == 1L, s$dtdth, s$censor_date)
  # Assume same-month death follows index by half a month; do not move index/FI dates.
  s$surv_end_date <- s$surv_end_date_recorded + s$followup_adjustment_months
  s$surv_time_recorded <- (s$surv_end_date_recorded - s$index_date) / 12
  s$surv_time <- (s$surv_end_date - s$index_date) / 12
  s$endpoint_reason <- ifelse(s$death_event == 1L, "death",
    ifelse(cancer_end <= admin_date, "own_cancer", "administrative"))
  s
}

jm_survival <- function(retained, deaths, admin_date = jm_admin_date) {
  jm_require_resolved_dates()
  jm_need(retained, c("trajectory_id", "id"), "Survival assignments")
  jm_assert(!anyNA(retained$trajectory_id) && !anyDuplicated(retained$trajectory_id),
    "Duplicate or missing survival assignment identifier.")
  # Death is one person-level source record, shared consistently by assignments.
  deaths <- jm_deaths(deaths)
  jm_assert(
    all(retained$id %in% deaths$id),
    "Some retained participants are absent from the death-source panel."
  )
  s <- dplyr::left_join(retained, deaths, by = "id")
  invalid_death <- !is.na(s$dtdth) & s$dtdth < s$index_date
  jm_assert(
    !any(invalid_death),
    "Death before index: an earlier recorded death month requires source review.",
    s[invalid_death, ],
    "invalid_death_at_or_before_index"
  )
  jm_assert(!any(s$role == "Control" &
    !is.na(s$cancer_dateca) &
    s$cancer_dateca <= s$index_date),
  "Retained control was not cancer-free at index.")
  jm_assert(all(s$role != "Case" |
    (!is.na(s$cancer_dateca) &
      s$index_date == s$cancer_dateca)),
  "Case index differs from own diagnosis date.")
  # Follow mortality to the common study end or a control's own cancer, independently of
  # their last questionnaire.
  s <- jm_endpoint_dates(s, admin_date)
  invalid_duration <- !is.finite(s$surv_time) | s$surv_time <= 0
  jm_assert(!any(invalid_duration), "Nonpositive index-to-endpoint duration.",
    s[invalid_duration, ], "invalid_followup_duration")
  jm_assert(all(s$surv_end_date <= s$censor_date), "Adjusted death exceeds censoring endpoint.")
  jm_assert(!anyDuplicated(s$trajectory_id), "Duplicate survival assignment.")
  as.data.frame(s)
}

jm_prepare <- function(matched, panel, assignments, cohort) {
  ledger <- jm_assignment_ledger(matched, assignments, cohort)
  survival <- jm_survival(ledger$retained, jm_deaths(panel))
  d <- dplyr::inner_join(
    ledger$long,
    survival[c("trajectory_id", "surv_end_date", "surv_end_date_recorded",
      "followup_adjusted_half_month", "followup_adjustment_months",
      "endpoint_reason", "surv_time", "surv_time_recorded")],
    by = "trajectory_id"
  )
  log <- list()
  record <- function(stage, x) {
    z <- x |>
      dplyr::group_by(Group) |>
      dplyr::summarise(rows = dplyr::n(), participants = dplyr::n_distinct(id),
        assignments = dplyr::n_distinct(trajectory_id), .groups = "drop")
    z$stage <- stage
    log[[length(log) + 1L]] <<- z
  }
  record("full_matched_assignments", ledger$all)
  record("all_assignments_before_FI", ledger$retained)
  record("full_matched_outcome_rows", ledger$long)
  record("assignment_outcome_rows", d)
  jm_assert(
    is.logical(d$post_own_cancer) && !anyNA(d$post_own_cancer),
    "Invalid post_own_cancer flag."
  )
  dated <- is.finite(d$worked_rtmnyr) & is.finite(d$Age_Centered)
  jm_assert(all(abs(d$Age_Centered[dated] - (d$worked_rtmnyr[dated] - d$index_date[dated]) / 12) < 1e-8),
    "Longitudinal and survival clocks do not share index date/month units.")
  expected_flag <- d$role == "Control" & !is.na(d$cancer_dateca) &
    d$cancer_dateca > d$index_date &
    !is.na(d$worked_rtmnyr) &
    d$worked_rtmnyr >= d$cancer_dateca
  jm_assert(
    identical(d$post_own_cancer, expected_flag),
    "Own-cancer flag disagrees with dates."
  )
  # Deliberate endpoint exclusions are logged; they are not passed to the model.
  keep <- dated & !d$post_own_cancer & d$worked_rtmnyr <= d$surv_end_date &
    !(d$endpoint_reason == "own_cancer" & d$worked_rtmnyr >= d$surv_end_date)
  excluded_rows <- d[!keep, c(
    "id",
    "trajectory_id",
    "Group",
    "role",
    "index_date",
    "cycle",
    "worked_rtmnyr",
    "surv_end_date",
    "post_own_cancer"
  )]
  d <- d[keep, ]
  record("within_followup", d)
  d <- d[is.finite(d$fi_score_nocancer) & stats::complete.cases(d[jm_covars]) &
    apply(d[c("index_age_z", jm_diet_covars)], 1, function(z) all(is.finite(z))), ]
  jm_assert(all(d$fi_score_nocancer >= 0 & d$fi_score_nocancer <= 1), "FI outside [0,1].")
  record("M2_complete_case", d)
  # Missing FI/M2 in one assignment must not remove another usable assignment.
  excluded_assignments <- survival[!survival$trajectory_id %in% d$trajectory_id, ]
  excluded_assignments$exclusion_reason <- rep("no_usable_FI_or_M2_rows",
    nrow(excluded_assignments))
  excluded_people <- excluded_assignments |>
    dplyr::filter(!id %in% d$id) |>
    dplyr::group_by(id) |>
    dplyr::summarise(
      assignments = dplyr::n(),
      roles = paste(sort(unique(role)), collapse = ";"),
      exclusion_reason = "no_assignment_with_usable_FI_and_M2",
      .groups = "drop"
    )
  survival <- survival[survival$trajectory_id %in% d$trajectory_id, ]
  jm_assert(
    nrow(survival) > 0 && length(unique(survival$Group)) == 2,
    "No two-arm JM cohort after exclusions."
  )
  jm_assert(
    all(is.finite(d$age_at_cycle)) &&
      max(abs(d$age_at_cycle - d$index_age - d$Age_Centered)) < 1e-8,
    "Attained-age clock mismatch."
  )
  d <- d[order(d$id, d$trajectory_id, d$Age_Centered, d$cycle), ]
  survival <- survival[order(survival$id, survival$trajectory_id), ]
  for (v in c("Group", jm_factors)) {
    lev <- if (v == "Group") c("Control", "Cancer Case") else if (is.factor(d[[v]])) levels(droplevels(d[[v]])) else sort(unique(as.character(d[[v]])))
    jm_assert(length(lev) >= 2, paste("Insufficient factor levels for M2:", v))
    d[[v]] <- factor(d[[v]], levels = lev)
    survival[[v]] <- factor(survival[[v]], levels = lev)
  }
  id_levels <- unique(survival$id)
  d$id <- factor(d$id, levels = id_levels)
  survival$id <- factor(survival$id, levels = id_levels)
  jm_assert(
    identical(unique(d$trajectory_id), survival$trajectory_id),
    "Longitudinal/survival assignment ordering mismatch."
  )
  jm_assert(all(d$Age_Centered <= d$surv_time + 1e-8), "FI after survival endpoint.")
  list(long = as.data.frame(d), survival = as.data.frame(survival),
    assignments = ledger$all, retained = ledger$retained,
    filter_log = dplyr::bind_rows(log), excluded_rows = excluded_rows,
    excluded_assignments = excluded_assignments, excluded_people = excluded_people,
    assignment_policy = "all_matched_assignments")
}

# Direct fitting calls must not reuse a prepared sample from an older date policy.
jm_validate_prepared_clock <- function(p) {
  # Direct fitting calls must also reject older prepared missing-category samples.
  for (data in list(p$long, p$survival)) {
    jm_need(data, jm_covars, "Prepared M2 covariates")
    jm_assert(all(stats::complete.cases(normalize_model_covariates(data)[jm_covars])) &&
      all(vapply(data[jm_factors], function(value) !"Missing" %in% levels(value), logical(1))),
      "Prepared M2 data contain missing covariates or a Missing factor level; regenerate preparation.")
  }
  s <- p$survival
  jm_need(s, c("trajectory_id", "id", "role", "index_date", "cancer_dateca", "dtdth",
    "surv_end_date", "surv_end_date_recorded", "surv_time", "surv_time_recorded",
    "followup_adjusted_half_month", "followup_adjustment_months", "death_event"),
    "Prepared survival data")
  expected <- jm_survival(
    s[c("trajectory_id", "id", "role", "index_date", "cancer_dateca")],
    jm_deaths(s[c("id", "dtdth")])
  )
  for (v in c("surv_end_date", "surv_end_date_recorded", "surv_time",
    "surv_time_recorded", "followup_adjusted_half_month",
    "followup_adjustment_months", "death_event")) {
    jm_assert(isTRUE(all.equal(s[[v]], expected[[v]], check.attributes = FALSE)),
      paste("Prepared survival clock differs from approved policy:", v))
  }
  jm_need(p$long, c("trajectory_id", "id", "role", "index_date",
    "worked_rtmnyr", "Age_Centered", "surv_time"), "Prepared longitudinal data")
  jm_assert(setequal(p$long$trajectory_id, p$survival$trajectory_id),
    "Prepared longitudinal and survival assignment sets differ.")
  row_index <- match(p$long$trajectory_id, s$trajectory_id)
  jm_assert(!anyNA(row_index) &&
    all(as.character(p$long$id) == as.character(s$id[row_index])) &&
    all(p$long$role == s$role[row_index]) &&
    all(p$long$index_date == s$index_date[row_index]) &&
    all(is.finite(p$long$worked_rtmnyr)) &&
    all(abs(p$long$Age_Centered -
      (p$long$worked_rtmnyr - s$index_date[row_index]) / 12) < 1e-8) &&
    all(is.finite(p$long$Age_Centered)) &&
    all(abs(p$long$surv_time - s$surv_time[row_index]) < 1e-8) &&
    all(p$long$Age_Centered <= s$surv_time[row_index] + 1e-8),
    "Prepared FI rows disagree with the approved survival endpoint.")
  invisible(TRUE)
}

jm_support <- function(d, min_cases = 50L, min_controls = 250L) {
  breaks <- c(-Inf, seq(-20, 20, 2), Inf)
  bins <- cut(d$Age_Centered, breaks, labels = FALSE, right = TRUE)
  tab <- data.frame(
    bin = seq_len(length(breaks) - 1L),
    lo = head(breaks, -1),
    hi = tail(breaks, -1)
  )
  for (g in c("Control", "Cancer Case")) {
    tab[[g]] <- vapply(
      tab$bin,
      function(k) length(unique(d$id[bins == k &
        d$Group == g])),
      integer(1)
    )
  }
  tab$support_ok <- tab[["Control"]] >= min_controls & tab[["Cancer Case"]] >= min_cases
  ref <- which(tab$lo == -2 & tab$hi == 0)
  window <- c(NA_real_, NA_real_)
  if (tab$support_ok[ref]) {
    left <- right <- ref
    while (left > 1 && tab$support_ok[left - 1]) left <- left - 1
    while (right < nrow(tab) && tab$support_ok[right + 1]) right <- right + 1
    window <- c(max(-20, tab$lo[left]), min(20, tab$hi[right]))
  }
  list(table = tab, window = window,
    theta_supported = all(is.finite(window)) && window[1] <= -8 && window[2] >= 8)
}

jm_extrapolation <- function(p, metadata) {
  ranges <- p$long |>
    dplyr::group_by(trajectory_id) |>
    dplyr::summarise(
      first_FI = min(Age_Centered),
      last_FI = max(Age_Centered),
      n_FI = dplyr::n(),
      n_pre = sum(Age_Centered < 0),
      n_post = sum(Age_Centered >= 0),
      .groups = "drop"
    )
  z <- dplyr::left_join(
    p$survival[c("trajectory_id", "id", "Group", "role", "index_date", "surv_time", "death_event")],
    ranges,
    by = "trajectory_id"
  )
  z$years_after_last_FI <- pmax(0, z$surv_time - pmax(0, z$last_FI))
  z$years_before_first_FI <- pmin(z$surv_time, pmax(0, z$first_FI))
  z$beyond_canonical_boundary <- pmax(0, z$surv_time - metadata$boundary_knots[2])
  z$beyond_cohort_FI <- pmax(0, z$surv_time - max(p$long$Age_Centered))
  z
}

jm_balance <- function(matched, prepared, cohort) {
  # Balance describes assignments; a person can occur in several sets or arms.
  # Report unique people separately, without applying inverse-reuse weights.
  a <- jm_assignment_ledger(matched, prepared$assignments, cohort)
  visits <- a$long |>
    dplyr::group_by(trajectory_id) |>
    dplyr::summarise(n_observed_FI = sum(is.finite(fi_score_nocancer)),
      preindex_FI = {
        ii <- which(is.finite(fi_score_nocancer) & Age_Centered < 0)
        if (length(ii)) fi_score_nocancer[ii[which.max(Age_Centered[ii])]] else NA_real_
    }, .groups = "drop")
  base <- dplyr::left_join(a$all, visits, by = "trajectory_id")
  base$n_observed_FI[is.na(base$n_observed_FI)] <- 0L
  base$index_year <- 1900 + base$index_date / 12
  if (!"base_pckgr" %in% names(base) && "base_pckgr" %in% names(a$long)) {
    smoking <- unique(a$long[c("trajectory_id", "base_pckgr")])
    jm_assert(!anyDuplicated(smoking$trajectory_id), "Inconsistent baseline pack-years.")
    base <- dplyr::left_join(base, smoking, by = "trajectory_id")
  }
  populations <- list(matched_assignments = base,
    retained_assignments_before_FI = base[base$selected, ],
    JM_complete_case = base[base$trajectory_id %in% prepared$survival$trajectory_id, ])
  rows <- list()
  for (pop in names(populations)) {
    d <- populations[[pop]]
    vars <- intersect(
      c("index_age", "index_year", jm_factors, jm_diet_covars, "preindex_FI", "n_observed_FI"),
      names(d)
    )
    for (v in vars) {
      categorical <- v %in% c(jm_factors, "base_pckgr")
      levels_v <- if (categorical) sort(unique(as.character(base[[v]][!is.na(base[[v]])]))) else "numeric"
      for (lev in levels_v) {
        x <- if (categorical) as.numeric(as.character(d[[v]]) == lev) else jm_numeric(d[[v]])
        case <- x[d$Group == "Cancer Case"]
        ctrl <- x[d$Group == "Control"]
        m1 <- mean(case, na.rm = TRUE)
        m0 <- mean(ctrl, na.rm = TRUE)
        denom <- if (categorical) sqrt((m1 * (1 - m1) + m0 * (1 - m0)) / 2) else sqrt((stats::var(case, na.rm = TRUE) + stats::var(ctrl, na.rm = TRUE)) / 2)
        smd <- if (is.finite(denom) &&
          denom > 0) (m1 - m0) / denom else if (isTRUE(m1 == m0)) 0 else NA_real_
        rows[[length(rows) + 1L]] <- data.frame(population = pop, variable = v, level = lev,
          case_mean_or_proportion = m1, control_mean_or_proportion = m0, smd = smd,
          n_case = sum(!is.na(case)), n_control = sum(!is.na(ctrl)),
          missing_case = sum(is.na(case)), missing_control = sum(is.na(ctrl)),
          count_unit = "matched_assignments",
          participants_case = dplyr::n_distinct(d$id[d$Group == "Cancer Case"]),
          participants_control = dplyr::n_distinct(d$id[d$Group == "Control"]))
      }
    }
  }
  dplyr::bind_rows(rows)
}

jm_formula <- function(metadata) {
  jm_validate_metadata(metadata)
  env <- new.env(parent = baseenv())
  env$knots <- metadata$knots
  env$boundary <- metadata$boundary_knots
  env$jm_spline_df <- jm_spline_df
  env$centers <- metadata$model_scaling[[jm_alignment_model]]$center[seq_len(jm_spline_df)]
  env$scales <- metadata$model_scaling[[jm_alignment_model]]$scale[seq_len(jm_spline_df)]
  basis <- function(t) {
    b <- splines::ns(t, knots = knots, Boundary.knots = boundary, intercept = FALSE)
    b <- matrix(as.numeric(b), nrow = length(t), ncol = jm_spline_df)
    b <- sweep(sweep(b, 2, centers, "-"), 2, scales, "/")
    colnames(b) <- paste0("S", seq_len(ncol(b)))
    b
  }
  environment(basis) <- env
  env$jm_time_basis <- basis
  stats::as.formula(
    paste(
      "fi_score_nocancer ~ Group * jm_time_basis(Age_Centered) +",
      paste(jm_covars, collapse = " + ")
    ),
    env = env
  )
}

jm_random_formula <- function() ~ 1 + I((index_age + Age_Centered - 60) / 4)

# Keep raw dietary columns in explicit companions; reject any second scaling.
jm_scale_data <- function(p, metadata) {
  jm_validate_metadata(metadata)
  sc <- metadata$model_scaling[[jm_alignment_model]]
  transform <- function(d) {
    jm_assert(
      !any(paste0(jm_diet_covars, "_raw") %in% names(d)),
      "M2 dietary covariates already scaled."
    )
    for (v in jm_diet_covars) {
      j <- match(v, sc$column)
      d[[paste0(v, "_raw")]] <- d[[v]]
      d[[v]] <- (d[[v]] - sc$center[j]) / sc$scale[j]
    }
    d
  }
  p$long <- transform(p$long)
  p$survival <- transform(p$survival)
  p$scaling <- sc
  p
}


jm_fit_components <- function(p, formula, run_dir) {
  # Both scientific gates apply to direct calls; neither has a runtime override.
  jm_require_resolved_dates()
  jm_require_frequentist_backend()
  jm_validate_prepared_clock(p)
  jm_assert(
    requireNamespace("nlme", quietly = TRUE) && requireNamespace("survival", quietly = TRUE),
    "nlme and survival are required."
  )
  d <- p$long
  s <- p$survival
  X <- stats::model.matrix(formula, d)
  jm_assert(qr(X)$rank == ncol(X), "M2 longitudinal fixed-effect matrix is rank deficient.")
  # Keep the requested correlated person intercept and attained-age slope.
  # Report failure directly; never change the random-effects model to obtain a fit.
  warnings <- character()
  error <- NULL
  start <- proc.time()[[3]]
  accepted <- tryCatch(
    withCallingHandlers(
      nlme::lme(fixed = formula,
        random = list(id = nlme::pdSymm(jm_random_formula())),
        data = d, method = "ML", na.action = stats::na.fail,
        control = nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 400,
          niterEM = 50, returnObject = FALSE)),
      warning = function(warning) {
        warnings <<- c(warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }),
    error = function(condition) {
      error <<- conditionMessage(condition)
      NULL
    })
  checks <- list(usable = FALSE, eigen_ratio = NA_real_, minimum_eigenvalue = NA_real_,
    apVar_available = FALSE)
  if (!is.null(accepted)) {
    checks <- jm_longitudinal_initializer_checks(accepted)
    if (!checks$usable) error <- checks$error
    jm_save(accepted, file.path(run_dir, "longitudinal_correlated_intercept_slope.rds"))
  }
  jm_write_csv(data.frame(rung = "correlated_intercept_slope", accepted = checks$usable,
    eigen_ratio = checks$eigen_ratio, minimum_eigenvalue = checks$minimum_eigenvalue,
    apVar_available = checks$apVar_available, elapsed_seconds = proc.time()[[3]] - start,
    warnings = paste(warnings, collapse = " | "), error = if (is.null(error)) "" else error),
    file.path(run_dir, "component_attempts.csv"))
  jm_assert(checks$usable,
    paste("Correlated intercept/slope LME failed; no fallback was attempted.", error))
  # Component coefficients use canonical M2-scaled spline/dietary columns.
  # The ML LME and Cox fits initialize the selected site; 4.7 retains its saved specification.
  # Model death after index with the same baseline M2 covariates used for FI.
  # Group selects a baseline hazard rather than a constant mortality coefficient.
  # The unqualified strata special is resolved inside the survival namespace.
  cox_formula <- jm_mortality_formula()
  XS <- stats::model.matrix(jm_mortality_formula(stratified = FALSE), s)
  jm_assert(qr(XS)$rank == ncol(XS), "M2 mortality design is rank deficient.")
  jm_assert(all(tapply(s$death_event, factor(s$Group, levels = jm_hazard_groups), sum) > 0),
    "Separate mortality baseline hazards require deaths in both groups.")
  warning_cox <- character()
  cox <- withCallingHandlers(survival::coxph(cox_formula, data = s, x = TRUE, model = TRUE,
    ties = "efron", na.action = stats::na.fail), warning = function(w) {
    warning_cox <<- c(warning_cox, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  jm_save(cox, file.path(run_dir, "cox_model.rds"))
  # Preserve the package's explicit nonconvergence warning as a failed fit.
  # Other warnings are saved; their presence alone does not reject an initializer.
  nonconvergence <- jm_cox_nonconvergence(warning_cox)
  jm_write_csv(data.frame(warning = warning_cox, nonconvergence = nonconvergence),
    file.path(run_dir, "cox_warnings.csv"))
  jm_assert(!any(nonconvergence) && is.null(cox$fail) &&
    all(is.finite(stats::coef(cox))) && all(is.finite(stats::vcov(cox))),
    paste("Cox component failed package convergence or finite-estimate checks:",
      paste(c(warning_cox[nonconvergence], cox$fail), collapse = " | ")))
  zph <- tryCatch(
    survival::cox.zph(cox),
    error = function(e) list(error = conditionMessage(e))
  )
  km <- survival::survfit(survival::Surv(surv_time, death_event) ~ Group, data = s)
  components <- list(
    longitudinal = accepted,
    survival = cox,
    zph = zph,
    km = km,
    random_structure = "correlated_intercept_slope",
    warnings = list(longitudinal = warnings, survival = warning_cox),
    fixed_formula = formula,
    covariance = "ML initialization only; 4.7 REML/person-clustered LME retains its saved spline specification"
  )
  jm_save(components, file.path(run_dir, "components.rds"))
  capture.output(summary(accepted), file = file.path(run_dir, "longitudinal_summary.txt"))
  capture.output(summary(cox), file = file.path(run_dir, "cox_summary.txt"))
  capture.output(print(zph), file = file.path(run_dir, "cox_ph_diagnostics.txt"))
  components
}

# The joint fit needs finite starting values and an invertible two-effect D.
# Very small positive variances and unavailable apVar are not rejection rules.
jm_longitudinal_initializer_checks <- function(fit) {
  result <- list(usable = FALSE, eigen_ratio = NA_real_, minimum_eigenvalue = NA_real_,
    apVar_available = is.matrix(fit$apVar) && all(is.finite(fit$apVar)), error = NULL)
  tryCatch({
    beta <- nlme::fixef(fit)
    D <- as.matrix(nlme::getVarCov(fit, type = "random.effects"))
    random_effects <- as.matrix(nlme::ranef(fit))
    jm_assert(length(beta) > 0L && all(is.finite(beta)) &&
      length(fit$sigma) == 1L && is.finite(fit$sigma) && fit$sigma > 0 &&
      identical(dim(D), c(2L, 2L)) && all(is.finite(D)) &&
      all(is.finite(random_effects)), "Unusable longitudinal initializer estimates.")
    D <- (D + t(D)) / 2
    eigenvalues <- tryCatch(eigen(D, symmetric = TRUE, only.values = TRUE)$values,
      error = function(error) NA_real_)
    result$eigen_ratio <- min(eigenvalues) / max(eigenvalues)
    result$minimum_eigenvalue <- min(eigenvalues)
    chol(D)
    result$usable <- TRUE
    result
  }, error = function(error) {
    result$error <- conditionMessage(error)
    result
  })
}

jm_cox_nonconvergence <- function(warnings) {
  grepl("Ran out of iterations and did not converge", warnings, fixed = TRUE)
}

jm_design <- function(p, formula, support) {
  d <- p$long
  reference <- data.frame(index_age_z = 0)
  for (v in jm_factors) {
    per_id <- d[!duplicated(d$id), v]
    counts <- table(per_id)
    reference[[v]] <- factor(names(counts)[which.max(counts)], levels = levels(d[[v]]))
  }
  for (v in jm_diet_covars) {
    jm_assert(
      paste0(v, "_raw") %in% names(d),
      "Prediction requires raw and scaled M2 dietary fields."
    )
    reference[[v]] <- mean(d[[paste0(v, "_raw")]])
  }
  raw_reference <- reference
  for (v in jm_diet_covars) {
    j <- match(v, p$scaling$column)
    reference[[v]] <- (reference[[v]] - p$scaling$center[j]) / p$scaling$scale[j]
  }
  rhs <- stats::delete.response(stats::terms(formula))
  grid <- function(t, g) {
    nd <- reference[rep(1, length(t)), , drop = FALSE]
    nd$Age_Centered <- t
    nd$Group <- factor(g, levels = c("Control", "Cancer Case"))
    nd
  }
  matrix_at <- function(t, g) stats::model.matrix(rhs, grid(t, g))
  difference <- function(t) matrix_at(t, "Cancer Case") - matrix_at(t, "Control")
  derivative <- function(t) (difference(t + 1e-4) - difference(t - 1e-4)) / 2e-4
  names_beta <- colnames(matrix_at(0, "Control"))
  times <- if (all(is.finite(support$window))) seq(support$window[1], support$window[2], 0.25) else numeric()
  empty <- matrix(numeric(), 0, length(names_beta), dimnames = list(NULL, names_beta))
  theta <- as.numeric((difference(8) - difference(0)) / 8 - (difference(0) - difference(-8)) / 8)
  names(theta) <- names_beta
  # Integrate the derivative accurately for the more closely spaced fixed knots.
  # The endpoint contrast above remains the saved estimand, exactly as in 8.1.
  average_slope <- function(lower, upper) {
    vapply(seq_along(names_beta), function(column) {
      integral <- stats::integrate(function(time) derivative(time)[, column],
        lower = lower, upper = upper, rel.tol = 1e-8, abs.tol = 1e-9)
      integral$value / (upper - lower)
    }, numeric(1))
  }
  numeric_theta <- average_slope(0, 8) - average_slope(-8, 0)
  # Independent basis-level check, followed by estimate-level check at inference.
  jm_assert(
    max(abs(theta - numeric_theta)) < 1e-5,
    "Endpoint/derivative theta basis mismatch."
  )
  list(times = times, control = if (length(times)) matrix_at(times, "Control") else empty,
    case = if (length(times)) matrix_at(times, "Cancer Case") else empty,
    difference = if (length(times)) difference(times) else empty,
    derivative = if (length(times)) derivative(times) else empty,
    theta = theta, numeric_theta = numeric_theta, theta_supported = support$theta_supported,
    reference = reference, raw_reference = raw_reference)
}


jm_configuration <- function(metadata, profile, provenance, project_dir) {
  analysis <- jm_site_settings(metadata$site)
  list(
    schema_version = 9L,
    analysis_id = analysis$analysis_id, site = analysis$site,
    cohort = analysis$cohort,
    spline_df = jm_spline_df,
    association_structure = "value_slope",
    random_structure = "correlated_intercept_slope",
    convergence_policy = "JM_documented_criteria_v1",
    assignment_policy = "all_matched_assignments",
    missing_covariate_policy = .model_covariate_policy,
    fitting_status = "Nemo_runs_frequentist_profiles_pending_validation",
    estimation_framework = "frequentist_joint_ML",
    uncertainty_method = "person_clustered_sandwich_CR0",
    cluster_key = "id",
    original_comparator = paste0("4.7_", analysis$site, " REML LME with its recorded covariance and spline specification"),
    alignment_model_id = jm_alignment_model,
    profile = profile,
    seed = 20260703L,
    selected_cohort = "all original matched assignments before assignment-specific FI/M2 exclusions",
    time_origin = "index; survival conditional on alive at index; pre-index FI retained as history",
    admin_date = jm_admin_date,
    admin_calendar_date = jm_admin_calendar_date,
    admin_date_precision = "month-coded analysis clock; eligible same-month deaths assigned 0.5 month; exact ordering assumed",
    own_cancer_censoring = TRUE,
    date_policy = jm_date_policy(),
    fixed_formula = jm_formula(metadata),
    random_formula = jm_random_formula(),
    covariates = jm_covars,
    knots = metadata$knots,
    boundary_knots = metadata$boundary_knots,
    spline_reference_model_id = metadata$spline_reference_model_id,
    canonical_scaling = metadata$model_scaling[[jm_alignment_model]],
    baseline_hazard = jm_baseline_hazard_specification(),
    mortality_formula = jm_mortality_formula(),
    covariate_timing = "assignment-specific index age; remaining M2 covariates from 1986",
    group_mortality_hr_status = "not_defined_group_stratified_baseline",
    theta_times = c(-8, 0, 8),
    hazard_regularization = "unpenalized ML; Bayesian second-difference smoothing prior removed",
    optimization = jm_frequentist_control(profile),
    validation_status = "model-free checks do not establish convergence, coverage or working-objective validity",
    input_hashes = provenance$hashes,
    script_hashes = hpfs_source_manifest("joint_modeling", project_dir),
    software_versions = vapply(c("JM", "nlme", "survival", "digest"),
      function(pkg) as.character(utils::packageVersion(pkg)), character(1))
  )
}


# 5. Frequentist joint estimation and person-clustered uncertainty ---------------
# The package supplies the spline-PH likelihood/optimizer; all assignment matrices are made
# here so that one person's roles never borrow each other's index or baseline.
jm_require_frequentist_backend <- function() {
  jm_assert(requireNamespace("JM", quietly = TRUE) &&
    requireNamespace("digest", quietly = TRUE), "JM and digest are required for frequentist joint estimation.")
  jm_assert(as.character(utils::packageVersion("JM")) == "1.5.2",
    "Frequentist adapter requires inspected JM 1.5.2; review a different version first.")
  expected <- c(
    splinePHGH.fit = "0f1cb3fd54a426f405301fdf3a0d73a7463c88eeb1109da7f525f6c39d7b8a65",
    LogLik.splineGH = "ac2b46ea402401b548473e09b959a4d50bd0b6a79022412756993f060d8132cd",
    Score.splineGH = "855287c48416d454e4246dea4e14fde6e4ed2e3a5746c817aab745e4d9b8d525",
    gauher = "0bb29d43e52c3495b0d96f7bd2c49567c52a654599f306bf9a939acf9ce0208e",
    gaussKronrod = "2e42d8b428c11bf0721b3bf656b8496d888904f7bc0e1d089e6c47480413fcb4"
  )
  actual <- vapply(names(expected), function(nm)
    digest::digest(body(get(nm, asNamespace("JM"))), algo = "sha256"), character(1))
  jm_assert(identical(actual, expected), "JM source differs from inspected likelihood/score implementation.")
  invisible(expected)
}

jm_frequentist_control <- function(profile) {
  jm_profile(profile)
  list(iter.EM = if (profile == "pilot") 10L else 120L,
    iter.qN = if (profile == "pilot") 40L else 350L,
    # Three points per random effect give nine intercept/slope combinations.
    # Accuracy still requires comparison with higher-point fits.
    only.EM = FALSE, optimizer = "optim", typeGH = "adaptive", GHk = 3L,
    # Use JM's documented defaults, without a separate project score cutoff.
    GKk = 15L, tol1 = 0.001, tol2 = 0.0001, tol3 = sqrt(.Machine$double.eps),
    numeriDeriv = "fd", eps.Hes = 1e-6, parscale = NULL,
    verbose = TRUE, score_step = 1e-5)
}

jm_check_frequentist_clock <- function(metadata) {
  jm_require_frequentist_backend()
  formula <- jm_formula(metadata)
  time <- c(-8, -4, 0, 4, 8)
  basis <- get("jm_time_basis", environment(formula))(time)
  scaling <- metadata$model_scaling[[jm_alignment_model]]
  expected <- splines::ns(time, knots = metadata$knots, Boundary.knots = metadata$boundary_knots)
  expected <- sweep(sweep(expected, 2L, scaling$center[seq_len(jm_spline_df)], "-"), 2L, scaling$scale[seq_len(jm_spline_df)], "/")
  error <- max(abs(basis - expected))
  weights <- get("gaussKronrod", asNamespace("JM"))(15L)
  jm_assert(error < 1e-10 && abs(sum(weights$wk) - 2) < 1e-10,
    "Frequentist time basis or survival integration origin failed.")
  data.frame(package_version = as.character(utils::packageVersion("JM")),
    value_max_error = error, negative_history_verified = TRUE, survival_origin = 0,
    random_time_center = 60, random_time_scale = 4)
}

# JM's spline-PH model allows each stratum its own baseline hazard. Keep the
# same quadratic basis and common knots, with independently estimated coefficients.
jm_hazard_groups <- c("Control", "Cancer Case")

jm_baseline_hazard_specification <- function() {
  c(jm_hazard_control[c("basis", "Bsplines_degree", "base_hazard_segments", "timescale_base_hazard")],
    list(stratified_by = "Group", strata = jm_hazard_groups,
      equal_strata_knots = TRUE, coefficients = "independent by group",
      covariate_effects = "shared across groups", association_effects = "shared across groups"))
}

jm_mortality_formula <- function(stratified = TRUE) {
  terms <- c(jm_covars, if (stratified) "strata(Group)")
  stats::as.formula(paste("survival::Surv(surv_time, death_event) ~",
    paste(terms, collapse = " + ")), env = asNamespace("survival"))
}

jm_frequentist_matrices <- function(p, formula, structure = "value_slope", control = jm_frequentist_control("full")) {
  jm_validate_prepared_clock(p)
  jm_require_frequentist_backend()
  jm_assert(identical(structure, "value_slope"), "Unknown FI-mortality association.")
  d <- p$long[order(as.character(p$long$id), as.character(p$long$trajectory_id), p$long$Age_Centered), ]
  s <- p$survival[order(as.character(p$survival$id), as.character(p$survival$trajectory_id)), ]
  people <- unique(as.character(d$id))
  id <- match(as.character(d$id), people)
  idT <- match(as.character(s$id), people)
  jm_assert(!anyNA(idT) && identical(unique(idT), seq_along(people)),
    "Longitudinal and mortality person order differs.")
  # Match fields through the assignment key, never through a first row per person.
  assignment_rows <- d[match(as.character(s$trajectory_id), as.character(d$trajectory_id)), ]
  jm_assert(!anyNA(assignment_rows$trajectory_id) &&
    identical(as.character(assignment_rows$id), as.character(s$id)), "Assignment/person join failed.")
  for (v in c("Group", "index_age", "index_date", jm_covars)) {
    jm_assert(isTRUE(all.equal(as.character(assignment_rows[[v]]), as.character(s[[v]]))),
      paste("Survival/FI assignment baseline differs:", v))
  }
  rhs <- stats::delete.response(stats::terms(formula))
  at <- function(data, time) {
    data$Age_Centered <- time
    stats::model.matrix(rhs, data)
  }
  slope_at <- function(data, time) (at(data, time + 0.001) - at(data, time - 0.001)) / 0.002
  random_at <- function(data, time) cbind(1, (data$index_age + time - 60) / 4)
  T <- s$surv_time
  kronrod <- get("gaussKronrod", asNamespace("JM"))(control$GKk)
  times <- as.vector(t(outer(T / 2, kronrod$sk + 1)))
  integration_rows <- rep(seq_len(nrow(s)), each = control$GKk)
  history <- assignment_rows[integration_rows, ]
  X <- at(d, d$Age_Centered)
  Xtime <- at(assignment_rows, T)
  Xs <- at(history, times)
  # Preserve the quadratic, nine-segment identity-time B-spline basis. ML has
  # no Bayesian second-difference smoothing prior; record that difference.
  lower <- sqrt(.Machine$double.eps)
  upper <- max(T) + 0.001
  breaks <- seq(lower, upper, length.out = jm_hazard_control$base_hazard_segments + 1L)
  knots <- c(rep(lower, 2L), breaks, rep(upper, 2L))
  strata <- factor(s$Group, levels = jm_hazard_groups)
  jm_assert(!anyNA(strata) && all(table(strata) > 0), "Both approved hazard groups are required.")
  basis <- splines::splineDesign(knots, T, ord = 3L)
  integration_basis <- splines::splineDesign(knots, times, ord = 3L)
  # This is JM's block design: each assignment activates only its own group's
  # baseline coefficients, including every mortality integration time.
  W2 <- do.call(cbind, lapply(jm_hazard_groups, function(group) basis * (strata == group)))
  W2s <- do.call(cbind, lapply(jm_hazard_groups, function(group)
    integration_basis * (strata[integration_rows] == group)))
  coefficient_groups <- rep(jm_hazard_groups, each = ncol(basis))
  coefficient_names <- paste0("bs", rep(seq_len(ncol(basis)), length(jm_hazard_groups)),
    "(", coefficient_groups, ")")
  colnames(W2) <- colnames(W2s) <- coefficient_names
  W <- stats::model.matrix(jm_mortality_formula(stratified = FALSE), s)
  W <- W[, colnames(W) != "(Intercept)", drop = FALSE]
  # Rank is checked before component fitting. Matrix-only clock fixtures need
  # not be large enough to estimate every baseline coefficient.
  x <- list(X = X, Z = random_at(d, d$Age_Centered), W = W,
    Xtime = Xtime, Ztime = random_at(assignment_rows, T),
    Xs = Xs, Zs = random_at(history, times), idT = idT, nRisks = 1L,
    WintF.vl = matrix(1, nrow(s), 1L), WintF.sl = matrix(1, nrow(s), 1L),
    Ws.intF.vl = matrix(1, length(times), 1L), Ws.intF.sl = matrix(1, length(times), 1L),
    P = T / 2, st = times, wk = kronrod$wk, W2 = W2, W2s = W2s)
  # All beta columns are retained, including zero derivatives of baseline
  # terms. This avoids missing-index behavior in the package's both-link score.
  x$Xtime.deriv <- slope_at(assignment_rows, T)
  x$Xs.deriv <- slope_at(history, times)
  x$Ztime.deriv <- cbind(0, rep(1 / 4, nrow(s)))
  x$Zs.deriv <- cbind(0, rep(1 / 4, length(times)))
  colnames(x$Z) <- colnames(x$Ztime) <- colnames(x$Zs) <- c("(Intercept)", "attained_age_slope")
  for (z in x) if (is.numeric(z)) jm_assert(all(is.finite(z)), "Nonfinite frequentist design values.")
  list(x = x, y = list(y = d$fi_score_nocancer, logT = log(T), d = s$death_event,
    strata = strata), id = id, people = people,
    assignments = as.character(s$trajectory_id), integration_rows = integration_rows,
    integration_time = times, index_age = s$index_age,
    knots = setNames(rep(list(knots), length(jm_hazard_groups)), jm_hazard_groups),
    baseline_coefficient_groups = setNames(coefficient_groups, coefficient_names), structure = structure,
    derivForm = list(indFixed = seq_len(ncol(X)), indRandom = 1:2))
}

# Stabilizing every person's integral prevents a long reused history from being
# silently omitted by the package's filtering of nonfinite log likelihoods.
jm_log_integral <- function(log_density, weights, determinant = 1) {
  log_density <- as.matrix(log_density)
  jm_assert(length(weights) == ncol(log_density) && all(is.finite(weights)) && all(weights > 0),
    "Invalid quadrature weights.")
  total <- sweep(log_density, 2L, log(as.numeric(weights)), "+")
  total <- total + log(determinant)
  shifts <- apply(total, 1L, max)
  jm_assert(all(is.finite(shifts)), "A person has no finite joint quadrature contribution; no person was dropped.")
  value <- shifts + log(rowSums(exp(total - shifts)))
  jm_assert(all(is.finite(value)), "Nonfinite person-level marginal log contribution.")
  value
}

jm_central_person_scores <- function(person_loglik, parameters, step = 1e-5) {
  reference <- person_loglik(parameters)
  jm_assert(length(reference) > 1L && all(is.finite(reference)) && all(is.finite(parameters)),
    "Invalid person-level score input.")
  scores <- matrix(NA_real_, length(reference), length(parameters))
  for (j in seq_along(parameters)) {
    delta <- step * max(1, abs(parameters[j]))
    plus <- minus <- parameters
    plus[j] <- plus[j] + delta
    minus[j] <- minus[j] - delta
    a <- person_loglik(plus)
    b <- person_loglik(minus)
    jm_assert(length(a) == length(reference) && length(b) == length(reference) &&
      all(is.finite(a)) && all(is.finite(b)), "Invalid perturbed person contributions.")
    scores[, j] <- (a - b) / (2 * delta)
  }
  colnames(scores) <- names(parameters)
  scores
}

jm_person_sandwich <- function(scores, information, people) {
  scores <- as.matrix(scores)
  information <- as.matrix(information)
  jm_assert(nrow(scores) == length(people) && !anyDuplicated(people) && !anyNA(people),
    "Sandwich needs one score row per unique person.")
  jm_assert(identical(dim(information), rep(ncol(scores), 2L)) &&
    all(is.finite(scores)) && all(is.finite(information)), "Invalid full-joint scores/information.")
  asymmetry <- max(abs(information - t(information))) / max(1, max(abs(information)))
  information <- (information + t(information)) / 2
  eigenvalues <- tryCatch(eigen(information, symmetric = TRUE, only.values = TRUE)$values,
    error = function(error) NA_real_)
  # Use ordinary Cholesky factorization, without an eigenvalue-ratio cutoff.
  factor <- tryCatch(chol(information), error = function(error) stop(
    "Full-joint information is singular or not positive definite; no covariance fallback. ",
    conditionMessage(error), call. = FALSE))
  bread <- chol2inv(factor)
  # CR0: no CR2 leverage correction is claimed for this nonlinear joint model.
  influence <- scores %*% bread
  covariance <- crossprod(influence)
  covariance <- (covariance + t(covariance)) / 2
  jm_assert(all(is.finite(covariance)) && all(diag(covariance) > 0), "Invalid sandwich covariance.")
  dimnames(covariance) <- dimnames(information)
  score_total <- colSums(scores)
  score_scale <- sqrt(colSums(scores^2))
  standardized <- abs(score_total) / score_scale
  standardized[score_scale == 0 & score_total == 0] <- 0
  list(covariance = covariance, model_covariance = bread,
    clusters = length(people), cluster_key = "id", type = "CR0 full-joint person-clustered sandwich",
    information_eigen_ratio = min(eigenvalues) / max(eigenvalues),
    information_asymmetry = asymmetry,
    standardized_score = max(standardized))
}

# Work on local function copies. The installed JM namespace is never modified.
# The optimizer and analytic score remain the established package implementation.
jm_frequentist_backend <- function() {
  jm_require_frequentist_backend()
  ns <- asNamespace("JM")
  backend <- new.env(parent = ns)
  backend$jm_log_integral <- jm_log_integral
  backend$jm_require_resolved_dates <- jm_require_resolved_dates
  backend$jm_finalize <- function(result, person_loglik, parameters, analytic_score) {
    names(parameters) <- colnames(result$Hessian)
    result$parameters <- parameters
    result$person_loglik <- person_loglik(parameters)
    result$logLik <- sum(result$person_loglik)
    result$uncertainty <- tryCatch({
      scores <- jm_central_person_scores(person_loglik, parameters)
      discrepancy <- max(abs(colSums(scores) + analytic_score) / (1 + abs(colSums(scores))))
      covariance <- jm_person_sandwich(scores, result$Hessian, seq_len(nrow(scores)))
      covariance$score_discrepancy <- discrepancy
      covariance$scores <- scores
      covariance$status <- "computed_pending_diagnostics"
      covariance
    }, error = function(e) list(status = "failed", error = conditionMessage(e)))
    result
  }
  # The marginal contribution is identical to the package's quadrature integral,
  # but uses log-sum-exp and fails rather than discarding nonfinite people.
  likelihood <- get("LogLik.splineGH", ns)
  statements <- as.list(body(likelihood))
  cut <- which(vapply(statements, function(z) is.call(z) && identical(z[[1]], as.name("<-")) &&
    identical(z[[2]], as.name("p.ytb")), logical(1)))
  jm_assert(length(cut) == 1L, "Unexpected JM marginal likelihood body.")
  tail <- quote({
    determinant <- if (control$typeGH == "simple") 1 else VCdets
    person <- jm_log_integral(log.p.yb + log.p.tb + log.p.b, wGH, determinant)
    if (isTRUE(.jm_return_person)) person else -sum(person)
  })
  body(likelihood) <- as.call(c(statements[seq_len(cut - 1L)], as.list(tail)[-1L]))
  # Every fitter/score density normalization uses a person-specific shift. The
  # shift cancels in posterior quadrature weights and is restored in logLik.
  replacements <- 0L
  stabilize <- function(z) {
    if (!is.call(z)) return(z)
    if (identical(z[[1]], as.name("<-")) && identical(z[[2]], as.name("p.ytb")) &&
      is.call(z[[3]]) && identical(z[[3]][[1]], as.name("exp"))) {
      replacements <<- replacements + 1L
      return(quote({
        .jm_log_density <- log.p.yb + log.p.tb + log.p.b
        .jm_log_shift <- apply(.jm_log_density, 1L, max)
        if (any(!is.finite(.jm_log_shift))) stop("Nonfinite person integral; fitting stopped without dropping people.")
        p.ytb <- exp(.jm_log_density - .jm_log_shift)
      }))
    }
    if (identical(z, quote(log.p.yt <- log(p.yt))))
      return(quote(log.p.yt <- log(p.yt) + .jm_log_shift))
    if (identical(z, quote(sum(log.p.yt[is.finite(log.p.yt)], na.rm = TRUE))))
      return(quote(sum(log.p.yt)))
    # Single-bracket replacement preserves literal NULL arguments in R calls.
    for (i in seq_along(z)[-1L]) z[i] <- list(stabilize(z[[i]]))
    z
  }
  fitter <- get("splinePHGH.fit", ns)
  score <- get("Score.splineGH", ns)
  body(fitter) <- stabilize(body(fitter))
  body(score) <- stabilize(body(score))
  jm_assert(replacements == 3L, "Unexpected JM density-normalization sites.")
  parts <- as.list(body(fitter))
  # Direct backend calls must also enforce the approved date policy before any
  # matrix setup, EM update or optimizer. There is no environment override.
  parts <- append(parts, list(quote(jm_require_resolved_dates())), after = 1L)
  result_expression <- parts[[length(parts)]]
  parts[[length(parts)]] <- substitute({
    result <- RESULT
    .jm_return_person <- TRUE
    person_loglik <- LogLik.splineGH
    jm_finalize(result, person_loglik, unlist(thetas), Score)
  }, list(RESULT = result_expression))
  body(fitter) <- as.call(parts)
  backend$.jm_return_person <- FALSE
  environment(likelihood) <- environment(score) <- environment(fitter) <- backend
  backend$LogLik.splineGH <- likelihood
  backend$Score.splineGH <- score
  # These closures are rebound by JM inside its local fitting frame.
  for (nm in c("opt.survSplinePH", "gr.survSplinePH", "opt.longSplinePH", "gr.longSplinePH", "H.longSplinePH"))
    backend[[nm]] <- get(nm, ns)
  backend$splinePHGH.fit <- fitter
  backend
}

jm_fit_frequentist <- function(components, p, formula, config, structure) {
  jm_require_resolved_dates()
  jm_assert(identical(config$date_policy, jm_date_policy()), "Saved configuration differs from the approved date policy.")
  jm_require_frequentist_backend()
  jm_assert(identical(config$estimation_framework, "frequentist_joint_ML") &&
    identical(config$uncertainty_method, "person_clustered_sandwich_CR0"), "Unapproved joint estimation configuration.")
  jm_assert(identical(config$schema_version, 9L) &&
    identical(config$convergence_policy, "JM_documented_criteria_v1") &&
    identical(config$baseline_hazard, jm_baseline_hazard_specification()),
    "New fits require the group-stratified baseline-hazard configuration and documented JM convergence policy (schema 9).")
  default_controls <- c("tol1", "tol2", "tol3", "numeriDeriv", "eps.Hes")
  jm_assert(identical(config$optimization[default_controls],
    jm_frequentist_control(config$profile)[default_controls]),
    "New fits require JM's documented convergence and Hessian defaults.")
  jm_assert(identical(config$analysis_id, jm_site_settings(config$site)$analysis_id) &&
    identical(config$association_structure, "value_slope") &&
    identical(config$random_structure, "correlated_intercept_slope") &&
    identical(components$random_structure, "correlated_intercept_slope"),
    "8.6 requires the current-FI-plus-slope link and correlated person effects.")
  control <- config$optimization
  data <- jm_frequentist_matrices(p, formula, structure, control)
  fitY <- components$longitudinal
  beta <- nlme::fixef(fitY)
  jm_assert(identical(names(beta), colnames(data$x$X)), "Initializer and joint beta columns differ.")
  D <- as.matrix(nlme::getVarCov(fitY, type = "random.effects"))
  people <- data$people
  re <- as.matrix(nlme::ranef(fitY))
  jm_assert(setequal(rownames(re), people), "Initializer random effects do not match actual people.")
  control$ranef <- unname(re[people, , drop = FALSE])
  inverse_D <- solve(D)
  by_person <- split(seq_len(nrow(data$x$Z)), factor(data$id, levels = seq_along(people)))
  control$inv.chol.VCs <- lapply(by_person, function(rows) {
    information <- crossprod(data$x$Z[rows, , drop = FALSE]) / fitY$sigma^2 + inverse_D
    solve(chol(information))
  })
  control$det.inv.chol.VCs <- vapply(control$inv.chol.VCs, det, numeric(1))
  control$inv.chol.VC <- solve(chol(inverse_D))
  control$det.inv.chol.VC <- det(control$inv.chol.VC)
  control$knots <- data$knots
  jm_assert(all(colSums(data$x$W2) > 0),
    "A group has no follow-up support for a baseline spline coefficient; review knots before fitting.")
  control$ord <- 3L
  gamma <- stats::coef(components$survival)[colnames(data$x$W)]
  jm_assert(all(is.finite(gamma)), "Mortality initializer columns differ from joint design.")
  rates <- tapply(data$y$d, data$y$strata, sum) /
    tapply(exp(data$y$logT), data$y$strata, sum)
  jm_assert(all(is.finite(rates)) && all(rates > 0), "Each hazard group needs deaths and positive follow-up.")
  initial <- list(betas = beta, sigma = fitY$sigma, gammas = gamma,
    alpha = 0, Dalpha = 0,
    gammas.bs = unname(log(rates[data$baseline_coefficient_groups])),
    D = D)
  backend <- jm_frequentist_backend()
  warnings <- character()
  fit <- withCallingHandlers(
    backend$splinePHGH.fit(data$x, data$y, data$id, initial,
      "both", data$derivForm, control),
    warning = function(warning) {
      warnings <<- c(warnings, conditionMessage(warning))
      invokeRestart("muffleWarning")
    })
  fit$warnings <- warnings
  fit$convergence_policy <- config$convergence_policy
  fit$control <- control[c("GHk", "GKk", "iter.EM", "iter.qN", "typeGH", "knots", "ord",
    "tol1", "tol2", "tol3", "numeriDeriv", "eps.Hes")]
  fit$baseline_hazard <- c(config$baseline_hazard,
    list(coefficient_groups = data$baseline_coefficient_groups,
      followup_range = tapply(exp(data$y$logT), data$y$strata, range)))
  jm_assert(identical(names(fit$coefficients$gammas.bs), names(data$baseline_coefficient_groups)),
    "JM baseline coefficient order differs from the group-stratified design.")
  fit$assignment_mapping <- list(history_key = "trajectory_id", random_effect_key = "id",
    people = length(people), assignments = length(data$assignments))
  fit$person_ids <- people
  if (!is.null(fit$uncertainty$scores)) rownames(fit$uncertainty$scores) <- people
  fit$structure <- structure
  fit$estimation_framework <- "frequentist_joint_ML"
  fit$coefficient_scale <- "JM Hessian: log(sigma); transformed Cholesky D; beta/gamma/association untransformed"
  fit$software <- list(JM = as.character(utils::packageVersion("JM")), source_hashes = jm_require_frequentist_backend())
  class(fit) <- c("hpfs_frequentist_jm", "list")
  fit
}

jm_frequentist_diagnostics <- function(fit) {
  u <- fit$uncertainty
  coefficients <- fit$coefficients
  required_coefficients <- c("betas", "sigma", "gammas", "alpha", "Dalpha", "gammas.bs", "D")
  finite_fit <- length(fit$logLik) == 1L && is.finite(fit$logLik) &&
    all(required_coefficients %in% names(coefficients)) &&
    all(lengths(coefficients[required_coefficients]) > 0L) &&
    all(is.finite(unlist(coefficients[required_coefficients]))) &&
    length(coefficients$sigma) == 1L && coefficients$sigma > 0
  if (finite_fit) finite_fit <- tryCatch({
    D <- as.matrix(coefficients$D)
    jm_assert(identical(dim(D), c(2L, 2L)), "Unsupported fitted random-effect covariance.")
    chol((D + t(D)) / 2)
    TRUE
  }, error = function(error) FALSE)
  covariance <- u$covariance
  usable_covariance <- identical(u$status, "computed_pending_diagnostics") &&
    is.matrix(covariance) && nrow(covariance) > 0L && nrow(covariance) == ncol(covariance) &&
    all(is.finite(covariance)) && all(diag(covariance) > 0)
  descriptive <- function(value) if (is.null(value)) NA_real_ else as.numeric(value)
  # Only the first three rows control output eligibility. Descriptive values
  # have no cutoffs, pass/fail classification or automatic severity labels.
  data.frame(check = c("optimizer_converged", "finite_fitted_quantities", "person_sandwich_computed",
      "standardized_score", "analytic_numeric_score", "information_eigen_ratio", "information_asymmetry"),
    value = c(descriptive(fit$convergence), as.numeric(finite_fit), as.numeric(usable_covariance),
      descriptive(u$standardized_score), descriptive(u$score_discrepancy),
      descriptive(u$information_eigen_ratio), descriptive(u$information_asymmetry)),
    required_for_release = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    pass = c(isTRUE(fit$convergence == 0), isTRUE(finite_fit), isTRUE(usable_covariance),
      rep(NA, 4L)))
}

jm_frequentist_release_eligible <- function(diagnostics) {
  required <- diagnostics$required_for_release
  any(required) && all(diagnostics$pass[required] %in% TRUE)
}

jm_frequentist_summaries <- function(fit, design) {
  jm_assert(identical(fit$convergence_policy, "JM_documented_criteria_v1"),
    "Historical joint fits retain their saved screening policy; do not re-release intervals under the current policy.")
  jm_assert(jm_frequentist_release_eligible(jm_frequentist_diagnostics(fit)),
    "Required package convergence, finite-estimate or covariance checks did not pass.")
  V <- fit$uncertainty$covariance
  beta <- fit$coefficients$betas
  beta_columns <- paste0("Y.", names(beta))
  jm_assert(all(beta_columns %in% colnames(V)), "Missing longitudinal block of full joint covariance.")
  Vbeta <- V[beta_columns, beta_columns, drop = FALSE]
  summarize <- function(X) {
    X <- X[, names(beta), drop = FALSE]
    estimate <- c(X %*% beta)
    variance <- rowSums((X %*% Vbeta) * X)
    jm_assert(all(is.finite(variance)) && all(variance >= -1e-12), "Invalid FI contrast variance.")
    se <- sqrt(pmax(variance, 0))
    data.frame(estimate = estimate, se = se, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se)
  }
  curves <- dplyr::bind_rows(lapply(c("control", "case", "difference", "derivative"), function(q) {
    if (!nrow(design[[q]])) return(NULL)
    cbind(data.frame(quantity = q, time = design$times), summarize(design[[q]]))
  }))
  theta <- data.frame(quantity = "theta", supported = design$theta_supported,
    estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_)
  if (design$theta_supported) theta[1, c("estimate", "se", "lower", "upper")] <-
    summarize(matrix(design$theta, 1L, dimnames = list(NULL, names(design$theta))))
  association <- function(value, column, label, scale) {
    se <- sqrt(V[column, column])
    data.frame(association = label, estimate = as.numeric(value), se = se,
      lower = value - 1.96 * se, upper = value + 1.96 * se,
      hr = exp(scale * value), hr_lower = exp(scale * (value - 1.96 * se)),
      hr_upper = exp(scale * (value + 1.96 * se)), increment = scale)
  }
  a <- fit$coefficients$alpha
  associations <- association(a, paste0("T.", names(a)), "current_value", 0.1)
  a <- fit$coefficients$Dalpha
  associations <- rbind(associations, association(a, paste0("T.", names(a)), "slope", 0.1))
  jm_assert(identical(fit$baseline_hazard$stratified_by, "Group") &&
    !any(grepl("^Group", names(fit$coefficients$gammas))),
    "Expected group-stratified baseline hazards without a constant Group coefficient.")
  # Preserve the established filename/schema without reporting a nonexistent HR.
  group_hr <- data.frame(association = character(), estimate = numeric(), se = numeric(),
    lower = numeric(), upper = numeric(), hr = numeric(), hr_lower = numeric(),
    hr_upper = numeric(), increment = numeric())
  list(curves = curves, theta = theta, associations = associations,
    group_mortality_hr = group_hr,
    group_mortality_hr_status = "not_defined_group_stratified_baseline",
    baseline_hazards = jm_frequentist_baseline_hazards(fit), covariance = fit$uncertainty$type)
}

# These baseline hazards set all mortality predictors, including FI, to zero.
# They describe the hazard component, not population-standardized mortality.
jm_frequentist_baseline_hazards <- function(fit) {
  coefficients <- fit$coefficients$gammas.bs
  groups <- fit$baseline_hazard$coefficient_groups
  V <- fit$uncertainty$covariance
  jm_assert(identical(names(coefficients), names(groups)), "Missing baseline coefficient/group mapping.")
  dplyr::bind_rows(lapply(jm_hazard_groups, function(group) {
    select <- which(groups == group)
    columns <- paste0("T.", names(coefficients)[select])
    jm_assert(all(columns %in% colnames(V)), "Missing baseline block of full joint covariance.")
    knots <- fit$control$knots[[group]]
    followup <- fit$baseline_hazard$followup_range[[group]]
    times <- seq(followup[1], followup[2], length.out = 201L)
    X <- splines::splineDesign(knots, times, ord = fit$control$ord)
    log_hazard <- c(X %*% coefficients[select])
    variance <- rowSums((X %*% V[columns, columns, drop = FALSE]) * X)
    jm_assert(all(is.finite(variance)) && all(variance >= -1e-12), "Invalid baseline hazard variance.")
    se <- sqrt(pmax(variance, 0))
    data.frame(Group = group, time = times, estimate = exp(log_hazard),
      lower = exp(log_hazard - 1.96 * se), upper = exp(log_hazard + 1.96 * se),
      log_hazard_se = se, reference = "all mortality predictors including FI set to zero")
  }))
}

predict.hpfs_frequentist_jm <- function(object, ...) stop("Use explicit assignment-aware project curve summaries.", call. = FALSE)
update.hpfs_frequentist_jm <- function(object, ...) stop("Run a new explicit project workflow; generic updating is unsupported.", call. = FALSE)

project_dir <- hpfs_project_root()
if (sys.nframe() == 0L) main()
