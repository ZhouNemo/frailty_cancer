# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Add fixed 1986 covariates and publish the canonical participant-cycle panel.

library(dplyr)
library(tidyr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  data_dir <- file.path(project, "Data")
  input <- readRDS(file.path(intermediate, "11_fi_classified.rds"))
  if (!is.data.frame(input) || !all(c("id", "cycle", "fi_score_nocancer", "cancer_index_dateca") %in% names(input)) ||
    !any(startsWith(names(input), "fi_"))) {
    stop("Expected the previous preparation step's long FI panel.")
  }
  fi_long <- input
  baseline_vars <- c(
    "base_calor",
    "base_sat",
    "base_diet_chol",
    "base_nblnk",
    "base_alco",
    "base_living"
  )

  required_source_vars <- c(
    "id",
    "cycle",
    "calor",
    "sat",
    "diet_chol",
    "nblnk",
    "alco",
    "living_arr"
  )

  missing_source_vars <- setdiff(required_source_vars, names(fi_long))

  if (length(missing_source_vars) > 0) {
    stop(
      "Missing required source variables in input dataset: ",
      paste(missing_source_vars, collapse = ", ")
    )
  }

  # Use the 1986 baseline values for adjustment rather than values collected after
  # cancer diagnosis.
  baseline_86 <- fi_long %>%
    filter(as.character(cycle) == "86")

  duplicate_baseline_ids <- baseline_86 %>%
    count(id, name = "baseline_rows") %>%
    filter(baseline_rows > 1)

  if (nrow(duplicate_baseline_ids) > 0) {
    stop(
      "Cycle 86 contains duplicate participant rows. Example duplicated ids: ",
      paste(head(duplicate_baseline_ids$id, 10), collapse = ", ")
    )
  }

  base_covariates <- baseline_86 %>%
    transmute(
      id = as.character(id),
      base_calor = as.numeric(as.character(calor)),
      base_sat = as.numeric(as.character(sat)),
      base_diet_chol = as.numeric(as.character(diet_chol)),
      base_nblnk = as.numeric(as.character(nblnk)),
      base_alco = as.numeric(as.character(alco)),
      base_living = factor(if_else(is.na(living_arr), "Missing", as.character(living_arr)))
    )

  fi_long_with_base <- fi_long %>%
    mutate(id = as.character(id)) %>%
    select(-any_of(baseline_vars)) %>%
    # Repeat each participant's baseline values across their FI observations by joining on id.
    left_join(base_covariates, by = "id")

  missing_summary <- fi_long_with_base %>%
    filter(as.character(cycle) == "86") %>%
    summarize(
      across(
        all_of(baseline_vars),
        list(
          missing_n = ~ sum(is.na(.x)),
          missing_pct = ~ round(mean(is.na(.x)) * 100, 2)
        ),
        .names = "{.col}_{.fn}"
      )
    ) %>%
    tidyr::pivot_longer(
      everything(),
      names_to = c("variable", ".value"),
      names_pattern = "(.+)_(missing_n|missing_pct)$"
    ) %>%
    arrange(match(variable, baseline_vars))

  base_living_missing_category <- sum(
    fi_long_with_base$cycle == "86" &
      !is.na(fi_long_with_base$base_living) &
      fi_long_with_base$base_living == "Missing"
  )
  print(missing_summary)
  message("Missing baseline living arrangement: ", base_living_missing_category)

  target <- file.path(data_dir, "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds")
  tmp <- tempfile(tmpdir = data_dir)
  on.exit(unlink(tmp))
  saveRDS(fi_long_with_base, tmp)
  if (!file.rename(tmp, target)) stop("Could not replace the final FI panel.")
  message("Saved ", target)
  invisible(target)
}

if (sys.nframe() == 0L) main()
