# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Extract the cohort sources once and retain the original nutrient file versions.
# Steps 04, 05 and 08 use these named tables without relying on a live workspace.

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  if (!requireNamespace("hpfs", quietly = TRUE) ||
    getNamespaceVersion("hpfs") < numeric_version("0.2.3")) {
    stop("Install hpfs 0.2.3 or later and restart R.")
  }
  dir.create(intermediate, recursive = TRUE, showWarnings = FALSE)

  # Smoking comes from the current derived files mapped by hpfs.
  covariates <- list(
    baseline = hpfs::load_hpfs_baseline(),
    followup = hpfs::load_hpfs_followup(),
    anthropometrics = hpfs::load_hpfs_anthropometrics(),
    activity = hpfs::load_hpfs_physact(),
    race = hpfs::load_hpfs_race(),
    deaths = hpfs::load_hpfs_deaths(),
    smoking = hpfs::load_hpfs_smoking(),
    nutrients = get_hpfs_nutrients()
  )

  target <- file.path(intermediate, "02_covariates.rds")
  saveRDS(covariates, target)
  message("Saved ", target)
  invisible(target)
}

# Keep the original nutrient layout and baseline-anchored series, including alcohol.
get_hpfs_nutrients <- function() {
  raw_root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
  nutrient_dir <- file.path(raw_root, "HPFS", "Qdata", "hp_dat_dtf")

  # Call in nutrition files where nutrient data is derived.
  # For reference, these are nutrition files, rather than the main questionnaire
  # files. These are available every 4 years and end in ".nts".
  # Use readr::read_fwf to read in, using columns defined in the corresponding
  # input file (/n/lab_storage/hpnh/ReadMacros/HPFS/input/). To find the file version called
  # by the SAS macro, go to /n/lab_storage/hpnh/ReadMacros/HPFS/hpstools/sasautos and
  # find the file name at the top of the program.

  h86_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h86_.040925.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor86 = c(7, 10),
      sat86 = c(108, 111),
      chol86 = c(130, 133),
      nblnk86 = c(350, 351),
      alco86 = c(1051, 1055)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h90_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h90_.040925.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor90 = c(7, 10),
      nblnk90 = c(639, 640),
      sat90 = c(223, 226),
      chol90 = c(374, 377),
      alco90 = c(474, 478)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h94_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h94_.040825.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor94 = c(7, 10),
      nblnk94 = c(813, 814),
      sat94 = c(194, 198),
      chol94 = c(357, 362),
      alco94 = c(472, 477)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h98_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h98_.032426.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor98 = c(7, 10),
      nblnk98 = c(786, 787),
      sat98 = c(261, 265),
      chol98 = c(490, 495),
      alco98 = c(595, 600)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h02_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h02_.031926.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor02 = c(7, 10),
      nblnk02 = c(1125, 1126),
      sat02 = c(345, 350),
      chol02 = c(651, 656),
      alco02 = c(799, 804)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h06_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h06_.031826.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor06 = c(7, 10),
      nblnk06 = c(11, 12),
      sat06 = c(412, 416),
      chol06 = c(628, 633),
      alco06 = c(843, 848)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h10_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h10_.032426.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor10 = c(7, 10),
      nblnk10 = c(1527, 1529),
      sat10 = c(555, 560),
      chol10 = c(766, 771),
      alco10 = c(990, 995)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h14_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h14_.031926.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor14 = c(7, 10),
      nblnk14 = c(1647, 1648),
      sat14 = c(566, 571),
      chol14 = c(877, 882),
      alco14 = c(1105, 1110)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  h18_nts <- readr::read_fwf(
    file = file.path(nutrient_dir, "h18_.031926.nts"),
    col_positions = readr::fwf_cols(
      id = c(1, 6),
      calor18 = c(7, 10),
      nblnk18 = c(1348, 1349),
      sat18 = c(495, 500),
      chol18 = c(598, 603),
      alco18 = c(799, 804)
    ),
    col_types = readr::cols(id = readr::col_double()),
    show_col_types = FALSE
  )

  # Merge dataframes
  list(
    h86_nts, h90_nts, h94_nts, h98_nts, h02_nts, h06_nts, h10_nts, h14_nts,
    h18_nts
  ) |>
    purrr::reduce(.f = \(x, y) dplyr::left_join(x, y, by = "id")) |>
    # Pivot from wide to long format
    tidyr::pivot_longer(
      cols = !"id",
      names_to = c(".value", "cycle"),
      names_pattern = "(...*)([[:digit:]]{2})$"
    ) |>
    dplyr::mutate(cycle = as.character(.data$cycle)) |>
    labelled::set_variable_labels(
      id = "Participant ID",
      cycle = "Questionnaire cycle",
      calor = "Total calories, kcal/d",
      nblnk = "Number of blank items",
      sat = "Saturated fat, g/d",
      chol = "Cholesterol, mg/d",
      alco = "Alcohol, g/d"
    )
}

if (sys.nframe() == 0L) main()
