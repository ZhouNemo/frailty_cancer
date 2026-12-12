# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Link the March 2024 all-cancer endpoint to the enriched participant-cycle panel.

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
  destination <- file.path(intermediate, "09_fi_cancer_records.rds")
  panel <- readRDS(file.path(intermediate, "08_fi_covariates.rds"))
  if (!all(c("id", "cycle", "fi_score", "alco") %in% names(panel)) ||
    any(grepl("^(cancer_|fi_score_nocancer)", names(panel)))) {
    stop("Expected the scored, nutrient-enriched panel before the cancer merge.")
  }
  # Keep the original release. The May 2026 eligibility rules differ.
  endpoint <- file.path(
    root, "HPFS/Endpoint/Cancer/AllCancer/2020",
    "Cancer2020_March2024_withduplicate.dat"
  )

  # 2. Fixed-width cancer layout
  # Define start positions for 2020
  starts_20 <- c(
    1, 8, 12, 16, 18, 19, 20, 21, 22, 24, 25, 26, 27, 29, 30, 31, 32, 33, 34, 35,
    36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 49, 52, 56, 58, 62, 66, 70,
    74, 77, 80, 83, 86, 90, 94, 98, 102, 105, 108, 111, 114, 118, 122, 126
  )

  # Define end positions for 2020
  ends_20 <- c(
    6, 11, 15, 16, 18, 19, 20, 21, 22, 24, 25, 26, 27, 29, 30, 31, 32, 33, 34, 35,
    36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48, 49, 54, 56, 60, 64, 68, 72,
    75, 78, 81, 84, 88, 92, 96, 100, 103, 106, 109, 112, 116, 120, 124, 128
  )

  # Define column names for 2020
  cols_20 <- c(
    "hpfsid", "dateca", "dod", "cancer", "mel", "lal", "other", "colorect",
    "lung", "carcin", "newag", "cancerp", "carcinp", "prosnoa1", "acan",
    "bladder", "pancreas", "kidney", "stomach", "liver", "brain",
    "sarcoma", "oralc", "status", "esoph", "leuk", "lymp_nh", "lymp_h",
    "myeloma", "pharyn", "oroph", "conf", "cancerdth", "icdx", "dupnum",
    "firsticd", "secondicd", "thirdicd", "fourthicd", "firstconf", "secondconf",
    "thirdconf", "fourthconf", "firstyodx", "secondyodx", "thirdyodx", "fourthyodx",
    "firstmm", "secondmm", "thirdmm", "fourthmm", "firstyy", "secondyy",
    "thirdyy", "fourthyy"
  )
  cases <- readr::read_fwf(
    endpoint, readr::fwf_positions(starts_20, ends_20, cols_20),
    # Use numeric IDs consistently with questionnaire records, including padded IDs.
    col_types = readr::cols(hpfsid = readr::col_double()),
    show_col_types = FALSE
  )
  if (nrow(readr::problems(cases)) || !nrow(cases) ||
    anyNA(cases$hpfsid) || anyDuplicated(cases$hpfsid)) {
    stop("Check the March 2024 cancer layout and participant IDs.")
  }

  # 3. Each participant may contribute many FI cycles but only one endpoint row.
  names(cases) <- paste0("cancer_", names(cases))
  names(cases)[1] <- "id"
  cases$id <- as.character(cases$id)
  # Keep the match indicator for step 13 even when the record has no usable date.
  panel$endpoint_linked <- panel$id %in% cases$id
  result <- dplyr::left_join(panel, cases, by = "id")
  if (nrow(result) != nrow(panel) || !any(!is.na(result$cancer_dateca)) ||
    !identical(result$id, panel$id) || !identical(result$cycle, panel$cycle)) {
    stop("Cancer linkage failed or changed the participant-cycle keys.")
  }
  print(summary(result[c("cancer_dateca", "cancer_cancer", "cancer_cancerdth")]))

  # 4. Replace only a compatible intermediate.
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(destination)) {
    previous <- readRDS(destination)
    if (!all(c("id", "cycle", "fi_score") %in% names(previous)) ||
      any(c("fi_score_nocancer", "cancer_index_dateca") %in% names(previous)) ||
      !identical(as.character(previous$id), as.character(panel$id)) ||
      !identical(as.character(previous$cycle), as.character(panel$cycle))) {
      stop("Existing Data intermediate has a different stage or keys. Review it first.")
    }
  }
  tmp <- tempfile(tmpdir = dirname(destination))
  on.exit(unlink(tmp))
  saveRDS(result, tmp)
  if (!file.rename(tmp, destination)) stop("Failed to replace the Data intermediate.")
  message("Saved ", destination)
  invisible(destination)
}

if (sys.nframe() == 0L) main()
