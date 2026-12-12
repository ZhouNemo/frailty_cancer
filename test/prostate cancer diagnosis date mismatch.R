# Purpose: Compare diagnosis months in the raw prostate casefile and all-cancer endpoint.
# Compare the casefile date with each dated ICD-9 185 report in the all-cancer file.
# Keep the original endpoint date and all report slots for reviewing disagreements.

compare_raw_prostate_dates <- function(audit_ids = NULL) {
  # 1. Settings and packages
  library(dplyr)
  library(readr)
  library(tidyr)
  
  raw_root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
  casefile_path <- Sys.getenv("HPFS_PROSTATE_CASEFILE")
  all_cancer_filename <- "Cancer2020_March2024_withduplicate.dat"
  all_cancer_path <- Sys.getenv("HPFS_CANCER_SOURCE")
  
  if (!nzchar(all_cancer_path)) {
    all_cancer_paths <- c(
      file.path(raw_root, "HPFS", "Endpoint", "Cancer", "AllCancer", "2020",
                all_cancer_filename),
      file.path("/proj/hpchds/hpchd0y/Cancer_2020_data", all_cancer_filename)
    )
    available_paths <- all_cancer_paths[file.exists(all_cancer_paths)]
    if (length(available_paths) == 0L) {
      stop("Set HPFS_CANCER_SOURCE to the full path to ", all_cancer_filename, ".")
    }
    all_cancer_path <- available_paths[[1L]]
  }
  if (!nzchar(casefile_path)) {
    casefile_path <- list.files(
      file.path(raw_root, "HPFS", "Endpoint", "Cancer", "Prostate"),
      pattern = "^pcacasefile2020_260929[.]rds$",
      recursive = TRUE, full.names = TRUE
    )
  }
  if (length(casefile_path) != 1L || !file.exists(casefile_path)) {
    stop("Set HPFS_PROSTATE_CASEFILE to the full path to pcacasefile2020_260929.rds.")
  }
  
  # 2. Load the two raw endpoint files.
  message("Prostate casefile: ", casefile_path)
  message("All-cancer endpoint: ", all_cancer_path)
  casefile <- readRDS(casefile_path)
  all_cancer_columns <- tribble(
    ~field,       ~start, ~end,
    "hpfsid",          1,    6,
    "dateca",          8,   11,
    "dod",            12,   15,
    "conf",           47,   48,
    "icdx",           52,   54,
    "dupnum",         56,   56,
    "firsticd",       58,   60,
    "secondicd",      62,   64,
    "thirdicd",       66,   68,
    "fourthicd",      70,   72,
    "firstconf",      74,   75,
    "secondconf",     77,   78,
    "thirdconf",      80,   81,
    "fourthconf",     83,   84,
    "firstyodx",      86,   88,
    "secondyodx",     90,   92,
    "thirdyodx",      94,   96,
    "fourthyodx",     98,  100,
    "firstmm",       102,  103,
    "secondmm",      105,  106,
    "thirdmm",       108,  109,
    "fourthmm",      111,  112,
    "firstyy",       114,  116,
    "secondyy",      118,  120,
    "thirdyy",       122,  124,
    "fourthyy",      126,  128
  )
  all_cancer <- read_fwf(
    all_cancer_path,
    fwf_positions(all_cancer_columns$start, all_cancer_columns$end,
                  all_cancer_columns$field),
    col_types = cols(hpfsid = col_character(), .default = col_integer()),
    na = c("", "."), progress = FALSE
  )
  stop_for_problems(all_cancer)
  
  # 3. Select casefile participants and keep every all-cancer row for them.
  casefile_fields <- c("id", "date", "dxyear", "cycle", "nodxdt", "conf")
  stopifnot(all(casefile_fields %in% names(casefile)))
  casefile <- as_tibble(casefile) %>%
    transmute(
      id = as.integer(as.character(id)),
      casefile_date_raw = date,
      casefile_date = as.numeric(as.character(date)),
      casefile_dxyear = dxyear,
      casefile_cycle = cycle,
      casefile_nodxdt = nodxdt,
      casefile_conf = conf
    )
  stopifnot(
    !anyNA(casefile$id),
    anyDuplicated(casefile$id) == 0L,
    all(is.na(casefile$casefile_date_raw) | is.finite(casefile$casefile_date))
  )
  if (!is.null(audit_ids)) {
    audit_ids <- unique(as.integer(as.character(audit_ids)))
    if (length(audit_ids) == 0L || anyNA(audit_ids) ||
        !all(audit_ids %in% casefile$id)) {
      stop("The supplied audit IDs must all be present in the raw prostate casefile.")
    }
    casefile <- filter(casefile, id %in% audit_ids)
  }
  endpoint_rows <- all_cancer %>%
    mutate(raw_row = row_number(), id = as.integer(hpfsid)) %>%
    filter(id %in% casefile$id)
  
  # 4. Compare the casefile date with the raw month/year of ICD-9 185 reports.
  # dateca may represent a different cancer when the participant has several.
  prostate_reports <- endpoint_rows %>%
    rename(endpoint_conf = conf) %>%
    pivot_longer(
      matches("^(first|second|third|fourth)"),
      names_to = c("report_slot", ".value"),
      names_pattern = "(first|second|third|fourth)(icd|conf|yodx|mm|yy)"
    ) %>%
    mutate(
      used_icdx = report_slot == "first" & is.na(icd) & icdx %in% 185L,
      all_cancer_prostate_month = if_else(
        between(yy, 0L, 150L) & between(mm, 1L, 12L),
        12L * yy + mm, NA_integer_
      )
    ) %>%
    filter(icd == 185L | used_icdx) %>%
    left_join(casefile, by = "id", relationship = "many-to-one") %>%
    mutate(months_casefile_minus_report = casefile_date - all_cancer_prostate_month)
  
  month_comparison <- prostate_reports %>%
    group_by(id) %>%
    summarise(
      n_prostate_reports = n(),
      n_distinct_prostate_months = n_distinct(all_cancer_prostate_month, na.rm = TRUE),
      first_report_month = if (all(is.na(all_cancer_prostate_month))) {
        NA_integer_
      } else {
        min(all_cancer_prostate_month, na.rm = TRUE)
      },
      matches_any_report = any(months_casefile_minus_report == 0, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Check dateca separately when the primary ICD identifies a prostate cancer.
  endpoint_date_comparison <- endpoint_rows %>%
    filter(icdx == 185L, !is.na(dateca)) %>%
    inner_join(select(casefile, id, casefile_date), by = "id") %>%
    group_by(id) %>%
    summarise(
      matches_any_prostate_dateca = if (is.na(first(casefile_date))) {
        NA
      } else {
        any(dateca == casefile_date)
      },
      .groups = "drop"
    )
  
  person_comparison <- casefile %>%
    left_join(count(endpoint_rows, id, name = "n_all_cancer_rows"), by = "id") %>%
    left_join(month_comparison, by = "id") %>%
    left_join(endpoint_date_comparison, by = "id") %>%
    mutate(
      result = case_when(
        is.na(casefile_date) ~ "Casefile diagnosis month missing",
        is.na(n_all_cancer_rows) ~ "ID absent from all-cancer file",
        is.na(n_prostate_reports) ~ "No ICD-9 185 report in all-cancer file",
        n_distinct_prostate_months == 0L ~ "All-cancer prostate report month missing",
        matches_any_report & n_distinct_prostate_months == 1L ~ "Same month in both files",
        matches_any_report ~ "Matches one of several all-cancer months",
        n_distinct_prostate_months == 1L ~ "Different month in the two files",
        TRUE ~ "Casefile month differs from all recorded prostate months"
      ),
      # Compare a single offset only when the endpoint has one distinct prostate month.
      months_casefile_minus_all_cancer = if_else(
        n_distinct_prostate_months == 1L, casefile_date - first_report_month, NA_real_
      ),
      nodxdt_label = tolower(trimws(as.character(casefile_nodxdt))),
      casefile_date_status = case_when(
        is.na(casefile_date) ~ "Missing date",
        nodxdt_label %in% c("1", "1-yes", "yes") ~ "Flagged by nodxdt",
        is.na(nodxdt_label) ~ "Available date without nodxdt flag",
        TRUE ~ "Unrecognized nodxdt value"
      )
    )
  
  # 5. Report participant counts and retain source rows for review on the cluster.
  mismatch_results <- c(
    "Different month in the two files",
    "Casefile month differs from all recorded prostate months"
  )
  mismatched_people <- filter(person_comparison, result %in% mismatch_results)
  mismatched_reports <- prostate_reports %>%
    semi_join(mismatched_people, by = "id") %>%
    select(id, casefile_date, all_cancer_prostate_month, months_casefile_minus_report,
           report_slot, mm, yy, icd, used_icdx, dateca, icdx, everything()) %>%
    arrange(id, raw_row, report_slot)
  summary_counts <- person_comparison %>%
    count(result, sort = TRUE) %>%
    mutate(percent = round(100 * n / nrow(person_comparison), 1))
  offsets <- mismatched_people %>%
    filter(n_distinct_prostate_months == 1L) %>%
    count(months_casefile_minus_all_cancer, casefile_date_status, sort = TRUE)
  endpoint_comparison <- mismatched_people %>%
    count(matches_any_prostate_dateca, sort = TRUE)
  # These records identify prostate cancer in both the primary ICD and first slot.
  # Their offsets help check the month numbering against the raw endpoint field.
  within_endpoint_offsets <- prostate_reports %>%
    filter(report_slot == "first", icdx == 185L, icd == 185L,
           !is.na(dateca), !is.na(all_cancer_prostate_month)) %>%
    transmute(id, months_dateca_minus_first_report = dateca - all_cancer_prostate_month) %>%
    distinct() %>%
    count(months_dateca_minus_first_report, sort = TRUE)
  
  cat("\nRaw-source comparison by participant\n")
  print(summary_counts, n = Inf)
  cat("\nMost frequent offsets for mismatches with one all-cancer month\n")
  print(head(offsets, 20L))
  cat("\nAmong mismatches, agreement with dateca when primary ICD is 185\n")
  print(endpoint_comparison)
  cat("\nWithin all-cancer file, dateca minus first report when both ICDs are 185\n")
  print(head(within_endpoint_offsets, 10L))
  
  invisible(list(
    summary = summary_counts,
    offsets = offsets,
    endpoint_comparison = endpoint_comparison,
    within_endpoint_offsets = within_endpoint_offsets,
    people = person_comparison,
    mismatched_people = mismatched_people,
    mismatched_reports = mismatched_reports,
    raw_all_cancer_rows = semi_join(endpoint_rows, mismatched_people, by = "id")
  ))
}

raw_date_audit <- compare_raw_prostate_dates(diagnosis_mismatches$id)

# Review the original fields for participants whose raw dates differ.
View(raw_date_audit$mismatched_reports)
