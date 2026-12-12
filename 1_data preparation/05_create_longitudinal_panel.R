# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Create one row per participant and biennial cycle and attach return dates.

library(dplyr)
library(tidyr)
library(stringr)

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  fi <- readRDS(file.path(intermediate, "04_fi_items_wide.rds"))
  sources <- readRDS(file.path(intermediate, "02_covariates.rds"))
  followup_df <- sources$followup
  baseline_df <- sources$baseline
  rm(sources)
  # 1. Attach return information by questionnaire year and baseline data by ID.
  cycles_target <- c("86", "88", "90", "92", "94", "96", "98", "00", "02", "04", "06", "08", "10", "12", "14", "16", "18", "20")
  followup_clean <- followup_df %>%
    mutate(
      id = as.character(id),
      cycle = str_pad(as.character(cycle), 2, pad = "0"),
      participated = if_else(rtmnyr > 0, 1, 0)
    ) %>%
    filter(cycle %in% cycles_target) %>%
    select(id, cycle, worked_rtmnyr = rtmnyr, participated) %>%
    distinct(id, cycle, .keep_all = TRUE)
  baseline_clean <- baseline_df %>%
    mutate(id = as.character(id)) %>%
    distinct(id, .keep_all = TRUE)

  # 2. Retain the complete cycle grid for logical imputation.
  fi_unique <- fi %>%
    mutate(id = as.character(id)) %>%
    distinct(id, .keep_all = TRUE)

  fi_long <- fi_unique %>%
    pivot_longer(
      cols = ends_with(cycles_target),
      names_to = c(".value", "cycle"),
      names_pattern = "(.*)(\\d{2})$"
    )
  fi_long_final <- fi_long %>%
    left_join(baseline_clean, by = "id") %>%
    left_join(followup_clean, by = c("id", "cycle")) %>%
    arrange(id, cycle)

  target <- file.path(intermediate, "05_fi_long.rds")
  saveRDS(fi_long_final, target)
  message("Saved ", target)
  invisible(target)
}

if (sys.nframe() == 0L) main()
