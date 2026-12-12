# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Merge current smoking, demographic and dietary covariates into the scored FI panel.
# Keep alcohol separate and include only the three alcohol-excluded AHEI variables.

library(dplyr)
library(stringr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  # 1. Load saved sources.
  data_dir <- file.path(project, "Data")
  target <- file.path(intermediate, "08_fi_covariates.rds")
  fi_long <- readRDS(file.path(intermediate, "07_fi_scored.rds"))
  sources <- readRDS(file.path(intermediate, "02_covariates.rds"))
  hp_data_list <- readRDS(file.path(intermediate, "01_questionnaires.rds"))
  diet <- readRDS(file.path(data_dir, "AHEI_longitudinal_1986_2018.rds"))

  # 2. Race and death are participant-level. Smoking and nutrients vary by cycle.
  smoking <- sources$smoking %>%
    mutate(id = as.character(id), cycle = str_pad(as.character(cycle), 2, pad = "0"))
  nutrients <- sources$nutrients %>%
    mutate(id = as.character(id), cycle = as.character(cycle)) %>%
    select(id, cycle, calor, sat, diet_chol = chol, nblnk, alco)

  panel <- fi_long %>%
    left_join(mutate(sources$race, id = as.character(id)), by = "id") %>%
    left_join(smoking, by = c("id", "cycle")) %>%
    left_join(mutate(sources$deaths, id = as.character(id)), by = "id")
  rm(fi_long, sources, smoking)

  # 3. The codes for living alone and living with a spouse reverse in 1988.
  cycles <- c("86", "88", "90", "92", "94", "96", "98", "00", "02", "04", "06", "08", "10", "12", "14", "16", "18", "20")
  extracted_list <- list()

  for (cyc in cycles) {
    df_name <- paste0("hp", cyc)

    if (df_name %in% names(hp_data_list)) {
      df <- hp_data_list[[df_name]]
      cols <- names(df)

      mar_col <- intersect(paste0(c("mar", "marital"), cyc), cols)[1]
      work_col <- intersect(paste0(c("work", "wrkst"), cyc), cols)[1]
      liv_col <- intersect(paste0(c("livng", "livar", "living"), cyc), cols)[1]

      c_wife <- paste0("lwife", cyc)
      c_alone <- paste0("lalon", cyc)
      c_nurs <- paste0("lnurs", cyc)
      c_aslv <- paste0("laslv", cyc)
      c_senior <- paste0("lsenior", cyc)
      c_fam <- paste0("lfam", cyc)

      temp_df <- data.frame(
        id = as.character(df$id),
        cycle = as.character(cyc),
        raw_mar = if (!is.na(mar_col)) df[[mar_col]] else NA,
        raw_work = if (!is.na(work_col)) df[[work_col]] else NA,
        raw_liv = if (!is.na(liv_col)) df[[liv_col]] else NA,
        raw_wife = if (c_wife %in% cols) df[[c_wife]] else NA,
        raw_alone = if (c_alone %in% cols) df[[c_alone]] else NA,
        raw_nurs = if (c_nurs %in% cols) df[[c_nurs]] else NA,
        raw_aslv = if (c_aslv %in% cols) df[[c_aslv]] else NA,
        raw_senior = if (c_senior %in% cols) df[[c_senior]] else NA,
        raw_fam = if (c_fam %in% cols) df[[c_fam]] else NA,
        stringsAsFactors = FALSE
      )

      temp_df <- temp_df %>%
        mutate(
          marital_status = case_when(
            is.na(raw_mar) ~ NA_character_,
            cycle %in% c("86", "88") & raw_mar == 1 ~ "Married",
            cycle %in% c("86", "88") & raw_mar == 2 ~ "Widowed",
            cycle %in% c("86", "88") & raw_mar == 3 ~ "Never Married",
            cycle %in% c("86", "88") & raw_mar == 4 ~ "Divorced/Separated",
            !cycle %in% c("86", "88") & raw_mar == 1 ~ "Married",
            !cycle %in% c("86", "88") & raw_mar == 2 ~ "Divorced/Separated",
            !cycle %in% c("86", "88") & raw_mar == 3 ~ "Widowed",
            !cycle %in% c("86", "88") & raw_mar == 4 ~ "Never Married",
            TRUE ~ NA_character_
          ),
          work_status = case_when(
            is.na(raw_work) ~ NA_character_,
            raw_work == 1 ~ "Full-time",
            raw_work == 2 ~ "Part-time",
            raw_work == 3 ~ "Retired",
            raw_work == 4 ~ "Disabled",
            raw_work == 5 ~ "Unemployed",
            TRUE ~ NA_character_
          ),
          living_arr = case_when(
            cycle == "86" & raw_liv == 1 ~ "Alone",
            cycle == "86" & raw_liv == 2 ~ "With spouse/partner",
            cycle == "88" & raw_liv == 1 ~ "With spouse/partner",
            cycle == "88" & raw_liv == 2 ~ "Alone",
            !is.na(raw_liv) & cycle %in% c("86", "88") & raw_liv == 3 ~ "With other family",
            !is.na(raw_liv) & cycle %in% c("86", "88") & raw_liv == 4 ~ "Other",
            !is.na(raw_liv) & !cycle %in% c("86", "88") & raw_liv == 1 ~ "Alone",
            !is.na(raw_liv) & !cycle %in% c("86", "88") & raw_liv == 2 ~ "With spouse/partner",
            !is.na(raw_liv) & !cycle %in% c("86", "88") & raw_liv == 3 ~ "With other family",
            !is.na(raw_liv) & !cycle %in% c("86", "88") & raw_liv == 4 ~ "Nursing home/Assisted Living",
            !is.na(raw_liv) & !cycle %in% c("86", "88") & raw_liv == 5 ~ "Other",
            is.na(raw_liv) & raw_nurs == 1 ~ "Nursing home/Assisted Living",
            is.na(raw_liv) & raw_aslv == 1 ~ "Nursing home/Assisted Living",
            is.na(raw_liv) & raw_senior == 1 ~ "Nursing home/Assisted Living",
            is.na(raw_liv) & raw_wife == 1 ~ "With spouse/partner",
            is.na(raw_liv) & raw_fam == 1 ~ "With other family",
            is.na(raw_liv) & raw_alone == 1 ~ "Alone",
            TRUE ~ NA_character_
          )
        ) %>%
        select(id, cycle, marital_status, work_status, living_arr)

      extracted_list[[cyc]] <- temp_df
    }
  }

  harmonized_covariates <- bind_rows(extracted_list)

  panel <- panel %>%
    left_join(harmonized_covariates, by = c("id", "cycle")) %>%
    left_join(nutrients, by = c("id", "cycle"))
  rm(hp_data_list, extracted_list, harmonized_covariates, nutrients)

  # 4. Calculate dietary histories before attaching them to the participating visits.
  result <- merge_ahei(panel, diet)
  columns <- c("ahei_noal", "base_ahei_noal", "cumavg_ahei_noal")
  for (key in unique(as.character(result$cycle))) {
    rows <- as.character(result$cycle) == key
    cat(
      "Cycle", key, "rows", sum(rows), "missing observed, baseline, cumulative:",
      colSums(is.na(result[rows, columns, drop = FALSE])), "\n"
    )
  }

  # 5. Verify the serialized file before replacing the intermediate.
  tmp <- tempfile(tmpdir = intermediate)
  on.exit(unlink(tmp))
  saveRDS(result, tmp)
  if (!identical(readRDS(tmp), result)) stop("FI save verification failed.")
  if (!file.rename(tmp, target)) stop("Failed to replace the FI intermediate.")
  message("Saved ", target)
  invisible(target)
}

merge_ahei <- function(panel, diet) {
  required <- c("id", "cycle", "fi_score", "alco")
  if (!all(required %in% names(panel)) ||
    any(c("fi_score_nocancer", "cancer_index_dateca") %in% names(panel))) {
    stop("Expected the scored FI panel with nutrients.")
  }
  added <- c("ahei_noal", "base_ahei_noal", "cumavg_ahei_noal")
  if (any(added %in% names(panel))) stop("AHEI columns already present. No overwrite.")
  if (!all(c("id", "cycle", "ahei_noal") %in% names(diet)) ||
    !is.numeric(diet$ahei_noal) || any(diet$ahei_noal < 0 | diet$ahei_noal > 100, na.rm = TRUE)) {
    stop("Invalid alcohol-excluded AHEI input.")
  }
  fi <- panel_keys(panel)
  food <- panel_keys(diet)
  if (!all(food$year %in% seq(1986, 2018, 4))) stop("Unexpected FFQ cycle.")
  food$score <- diet$ahei_noal
  food <- food[order(food$id, food$year), ]
  if (!any(food$id %in% fi$id)) stop("No shared participant IDs.")

  # Compute on the full dietary history, including FFQs absent from the FI panel.
  # Each nonmissing assessment contributes exactly once, including the current year.
  food$total <- ave(ifelse(is.na(food$score), 0, food$score), food$id, FUN = cumsum)
  food$count <- ave(as.integer(!is.na(food$score)), food$id, FUN = cumsum)
  food$average <- food$total / pmax(food$count, 1)
  food$average[food$count == 0] <- NA_real_

  # A rolling match takes the last cumulative mean available by this visit.
  # The individual score must still be from this exact cycle.
  last <- dplyr::left_join(
    fi, food,
    by = dplyr::join_by(id, closest(year >= year)),
    keep = TRUE, relationship = "many-to-one"
  )
  baseline <- food[food$year == 1986, ]
  result <- panel
  result$ahei_noal <- ifelse(last$year.x == last$year.y, last$score, NA_real_)
  result$base_ahei_noal <- baseline$score[match(fi$id, baseline$id)]
  result$cumavg_ahei_noal <- last$average
  if (any(last$year.y > last$year.x, na.rm = TRUE) ||
    any(result$cumavg_ahei_noal < 0 | result$cumavg_ahei_noal > 100, na.rm = TRUE) ||
    !identical(result$base_ahei_noal, result$base_ahei_noal[match(fi$id, fi$id)])) {
    stop("Check AHEI time alignment or cumulative score range.")
  }
  if (nrow(result) != nrow(panel) ||
    !all(vapply(names(panel), function(n) identical(panel[[n]], result[[n]]), logical(1)))) {
    stop("Linkage changed original FI data.")
  }
  result
}

panel_keys <- function(x) {
  cycle <- as.character(x$cycle)
  years <- seq(1986, 2020, 2)
  year <- years[match(cycle, sprintf("%02d", years %% 100))]
  id <- trimws(as.character(x$id))
  if (!length(id) || anyNA(year) || anyNA(id) || any(!grepl("^[0-9]+$", id))) {
    stop("Expected HPFS IDs and two-digit FI cycles.")
  }
  keys <- data.frame(id = as.integer(id), year = year)
  if (anyNA(keys) || anyDuplicated(keys)) stop("Invalid or duplicated participant-cycle key.")
  keys
}

if (sys.nframe() == 0L) main()
