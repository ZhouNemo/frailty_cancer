# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Extract questionnaire fields used for FI, living arrangements, work and marital status.
# Read the biennial cycles once for steps 04 and 08.

library(dplyr)
library(readr)
library(stringr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  raw_root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
  dictionary_dir <- file.path(raw_root, "ReadMacros", "HPFS", "dd")
  questionnaire_dir <- file.path(raw_root, "HPFS", "Qdata", "hp_dat_qqf")
  dir.create(intermediate, recursive = TRUE, showWarnings = FALSE)

  # 1. Field stems cover the cycle-specific names used in steps 04 and 08.
  stems <- c(
    "ablock", "ace", "aceinhb", "acetam", "actos", "albuterol", "ald", "alphb",
    "ambien", "analg", "andep", "ang", "angio", "antar", "antch", "antcon",
    "anthp", "antiarr", "antid", "antidep", "antihy", "antpsy", "arb", "aricept",
    "arth", "asp", "aspd", "aspfr", "asth", "avand", "avoda", "avodart",
    "baby", "balnc", "basp", "bblock", "benzo", "beta_agonists", "betab", "blad",
    "cabg", "calcb", "cart", "cblock", "ccblo", "celebrex", "chol", "chrx",
    "clau", "clop", "clopi", "colc", "coum", "couma", "cox2i", "crest",
    "crestor", "dact", "db", "dbal", "dflt", "diffst", "digox", "digoxin",
    "diur", "diver", "diverptb", "dvrt", "dxptb", "exelon", "farxiga", "fosamax",
    "fosmx", "frac", "gast", "gdul", "glau", "gout", "h2block", "hbp",
    "hfra", "hipf", "hypog", "hypogly", "ibupro", "insul", "insulin", "invokana",
    "januvia", "jardiance", "kidca", "lalon", "lasix", "laslv", "levo", "lfam",
    "limonestair", "lip", "lipit", "livar", "living", "livng", "lnurs", "lsenior",
    "lwife", "lymp", "macu", "maoi", "mar", "marital", "medpt", "medspt",
    "mel", "metfo", "metformin", "mev", "mi", "minor_tranq", "motrn", "mtrn",
    "namenda", "nasp", "ninsulinj", "nitr", "nsaid", "oa", "oanth", "ocan",
    "ochrx", "odxpt", "ohypo", "omedp", "onsai", "opioid", "orx", "ost",
    "ostat", "other_ba", "othermed", "otherslpmed", "othmed", "pace", "park", "pe",
    "peri", "prada", "pradaxa", "prav", "prava", "pril", "prilo", "prope",
    "propecia", "pros", "prosc", "proscar", "przc", "pulm", "q18pt", "q20pt",
    "q22pt", "q23pt", "q25pt", "q26pt", "q33pt", "razadyne", "sittv", "slpmed",
    "snri", "ssri", "ssris", "stat", "statpt", "ster", "steroid", "stk",
    "str", "strk", "tag", "tcyc", "theo", "thiaz", "thor", "tia",
    "tranq", "trazadone", "tric", "tyl", "ucol", "ulc", "val", "work",
    "wpace", "wrkst", "zoc", "zocor"
  )
  cycles <- sprintf("%02d", seq(1986, 2020, 2) %% 100)
  wanted <- c("id", as.vector(outer(stems, cycles, paste0)))

  # 2. Keep one data frame for each questionnaire, keyed by hp86 through hp20.
  questionnaires <- list()
  for (yy in cycles) {
    questionnaires[[paste0("hp", yy)]] <- read_hp_dataset(
      yy, dictionary_dir, questionnaire_dir, wanted
    )
  }

  target <- file.path(intermediate, "01_questionnaires.rds")
  saveRDS(questionnaires, target)
  message("Saved ", target)
  invisible(target)
}

read_hp_dataset <- function(year_code, dictionary_dir, questionnaire_dir, wanted) {
  # Determine Base Filenames
  suffix_years <- c("86", "88", "90", "94", "98")
  if (year_code %in% suffix_years) {
    base_name <- paste0("hp", year_code, "a")
  } else {
    base_name <- paste0("hp", year_code)
  }

  if (year_code == "88") {
    data_filename <- "hp88.jan2"
  } else {
    data_filename <- base_name
  }

  # Only the raw files use suffixes such as a or .jan2.
  dd_path <- file.path(dictionary_dir, paste0("hp", year_code, ".sas.dd"))
  data_path <- file.path(questionnaire_dir, data_filename)

  if (!file.exists(dd_path)) stop("Missing dictionary ", dd_path)
  if (!file.exists(data_path)) stop("Missing questionnaire ", data_path)

  # Parse Dictionary
  lines <- readLines(dd_path)
  regex_pattern <- "^\\s*([A-Za-z0-9_\\.]+)\\s+([A-Za-z]+)\\s*(\\d+)(.*)"
  matches <- str_match(lines, regex_pattern)

  vars_df <- data.frame(
    Variable = matches[, 2],
    Type = matches[, 3],
    Length = as.numeric(matches[, 4]),
    RestOfLine = trimws(matches[, 5]),
    stringsAsFactors = FALSE
  ) %>% filter(!is.na(Variable))

  # Intelligently extract Start Positions & Remove Overlays
  vars_df <- vars_df %>%
    mutate(
      first_token = str_extract(RestOfLine, "^\\S+"),
      # Identify if the token is an overlay pointer (starts with @)
      is_overlay = grepl("^@", first_token),
      # It is a start position ONLY if it's numbers/hyphens AND doesn't contain a ")"
      is_start_pos = grepl("^\\d+(-?\\d+)?$", first_token) & !grepl("\\)", first_token),
      # Extract the first number if it's a valid position
      Start = if_else(is_start_pos, as.numeric(sub("-.*", "", first_token)), NA_real_)
    ) %>%
    # Remove the SAS overlay variables so they don't break the sequence
    filter(!is_overlay)

  # Sequentially impute missing Start positions (Exactly how SAS does it)
  current_pointer <- 1
  for (i in seq_len(nrow(vars_df))) {
    if (!is.na(vars_df$Start[i])) {
      # If explicit start is given, jump the pointer there (e.g., id at 41)
      current_pointer <- vars_df$Start[i]
    } else {
      # If no start is given, start exactly where the last variable ended
      vars_df$Start[i] <- current_pointer
    }
    # Advance the pointer by the length of the current variable
    current_pointer <- vars_df$Start[i] + vars_df$Length[i]
  }

  # Finalize Variable DataFrame
  vars_df <- vars_df %>%
    mutate(End = Start + Length - 1) %>%
    distinct(Variable, .keep_all = TRUE) %>%
    select(Variable, Length, Start, End)

  # Safety Check: Ensure 'id' is captured correctly
  if (!any(vars_df$Variable == "id")) {
    vars_df <- bind_rows(
      data.frame(Variable = "id", Length = 6, Start = 41, End = 46),
      vars_df
    ) %>%
      arrange(Start) %>%
      distinct(Variable, .keep_all = TRUE)
  }

  # Resolve positions on the full layout before selecting any fields.
  vars_df <- filter(vars_df, Variable %in% wanted)
  print(paste("Reading:", year_code, "| Dict:", basename(dd_path), "| Vars:", nrow(vars_df)))


  read_fwf(
    file = data_path,
    col_positions = fwf_positions(
      start = vars_df$Start,
      end = vars_df$End,
      col_names = vars_df$Variable
    ),
    col_types = cols(.default = col_double()),
    trim_ws = TRUE,
    show_col_types = FALSE
  )
}

if (sys.nframe() == 0L) main()
