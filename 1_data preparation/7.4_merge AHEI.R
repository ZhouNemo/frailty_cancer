# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Add only the observed, 1986 and cumulative alcohol-excluded AHEI scores
# to the cancer-enriched FI intermediate, after step 7.3 and before step 8.

main <- function() {
  # 1. Load data
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  data_dir <- file.path(project, "Data")
  target <- file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED.rds")
  panel <- readRDS(target)
  diet <- readRDS(file.path(data_dir, "AHEI_longitudinal_1986_2018.rds"))

  # 2. Check stage and link without dropping any questionnaire rows.
  result <- merge_ahei(panel, diet)
  columns <- c("ahei_noal", "base_ahei_noal", "cumavg_ahei_noal")
  for (key in unique(as.character(result$cycle))) {
    rows <- as.character(result$cycle) == key
    cat("Cycle", key, "rows", sum(rows), "missing observed, baseline, cumulative:",
        colSums(is.na(result[rows, columns, drop = FALSE])), "\n")
  }

  # 3. Verify the serialized file before replacing the intermediate.
  tmp <- tempfile(tmpdir = data_dir)
  on.exit(unlink(tmp))
  saveRDS(result, tmp)
  if (!identical(readRDS(tmp), result)) stop("FI save verification failed.")
  if (!file.rename(tmp, target)) stop("Failed to replace the FI intermediate.")
  message("Saved ", target)
  invisible(target)
}

merge_ahei <- function(panel, diet) {
  required <- c("id", "cycle", "fi_score", "alco", "cancer_dateca")
  if (!all(required %in% names(panel)) ||
      any(c("fi_score_nocancer", "cancer_index_dateca") %in% names(panel))) {
    stop("Expected the step 7.3 cancer-enriched FI intermediate.")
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
    fi, food, by = dplyr::join_by(id, closest(year >= year)),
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
