# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Run the selected preparation steps in order, each in its own R session.
# In the RStudio Console, source this file and call main() or main(9, 12).

main <- function(start_step = 1, end_step = 13) {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  folder <- file.path(project, "Code", "1_data preparation")
  scripts <- c(
    "01_extract_questionnaires.R",
    "02_extract_covariates.R",
    "03_construct_ahei.R",
    "04_construct_fi_items.R",
    "05_create_longitudinal_panel.R",
    "06_impute_fi_items.R",
    "07_compute_fi.R",
    "08_merge_covariates.R",
    "09_merge_cancer_records.R",
    "10_compute_fi_without_cancer.R",
    "11_classify_cancer_events.R",
    "12_add_baseline_covariates.R",
    "13_generate_sample_flow.R"
  )

  if (length(start_step) != 1 || length(end_step) != 1 ||
    !start_step %in% seq_along(scripts) || !end_step %in% seq_along(scripts) ||
    start_step > end_step) {
    stop("Choose an ordered range of steps from 1 through 13.")
  }

  for (step in seq.int(start_step, end_step)) {
    script <- normalizePath(file.path(folder, scripts[step]), mustWork = TRUE)
    message("\nStarting ", scripts[step])
    started <- Sys.time()
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(script))
    seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    if (status != 0L) stop(scripts[step], " failed after ", round(seconds, 1), " seconds.")
    message("Finished ", scripts[step], " in ", round(seconds, 1), " seconds.")
  }
  message("Preparation steps ", start_step, " through ", end_step, " complete.")
}

if (sys.nframe() == 0L) main()
