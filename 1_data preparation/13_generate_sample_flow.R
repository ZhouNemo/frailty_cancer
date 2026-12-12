# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Summarize preparation for the manuscript flowchart. Read only saved panels.
# Count each person once per group and keep visit counts separate from people.

main <- function() {
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  intermediate <- file.path(project, "Data", "intermediate")
  output_dir <- file.path(project, "Results", "cancer", "data", "sample_flow")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. The full grid includes scheduled visits without a returned questionnaire.
  wide <- readRDS(file.path(intermediate, "04_fi_items_wide.rds"))
  initial <- counts("04", "Initial questionnaire cohort", wide$id, visits = NA_integer_)
  rm(wide)
  grid <- readRDS(file.path(intermediate, "05_fi_long.rds"))
  scheduled <- counts("05", "Scheduled participant-cycles", grid$id)
  rm(grid)

  # 2. Only the participation filter removes rows. Someone with a missed visit
  # can still contribute other visits and must not be counted as excluded.
  imputed <- readRDS(file.path(intermediate, "06_fi_imputed.rds"))
  before <- counts("06", "Before participation filter", imputed$id)
  all_ids <- unique(imputed$id)
  rm(imputed)
  scored <- readRDS(file.path(intermediate, "07_fi_scored.rds"))
  retained <- counts("07", "After participation filter", scored$id)
  retained$kind <- "filter"
  retained$participants_excluded <- length(setdiff(all_ids, scored$id))
  retained$visits_excluded <- before$visits - retained$visits
  original_fi <- availability("07", scored$id, scored$fi_score, "original FI")
  rm(scored)

  # 3. Distinguish an undated linked record from no all-cancer record.
  linked <- readRDS(file.path(intermediate, "09_fi_cancer_records.rds"))
  linked_ids <- unique(linked$id[linked$endpoint_linked])
  linkage <- counts("09", "Linked all-cancer record", linked$id[linked$endpoint_linked])
  rm(linked)
  final <- readRDS(file.path(project, "Data", "FI_longitudinal_1986_2020_IMPUTED_Cancer.rds"))
  outcome_fi <- availability("10", final$id, final$fi_score_nocancer, "cancer-excluded FI")
  has_record <- final$id %in% linked_ids
  dated <- !is.na(final$cancer_index_dateca)

  # 4. These groups describe participants after reconciliation. They do not
  # impose incident-case or risk-set eligibility criteria.
  flow <- rbind(
    initial, scheduled, before, retained, original_fi, linkage, outcome_fi,
    counts("11", "Linked with first cancer date", final$id[has_record & dated]),
    counts("11", "Linked without first cancer date", final$id[has_record & !dated]),
    counts("11", "No linked cancer record", final$id[!has_record]),
    counts("12", "Final preparation cohort", final$id)
  )
  print(flow, row.names = FALSE)
  write.csv(flow, file.path(output_dir, "preparation_sample_flow.csv"), row.names = FALSE)
  saveRDS(flow, file.path(output_dir, "preparation_sample_flow.rds"))
  invisible(flow)
}

counts <- function(step, description, ids, visits = length(ids)) {
  data.frame(step, description,
    kind = "descriptive",
    participants = length(unique(ids)), visits = visits,
    participants_excluded = NA_integer_, visits_excluded = NA_integer_
  )
}

availability <- function(step, ids, scores, measure) {
  # Classify people by any observed score. Count all retained visits for each group.
  observed <- ids %in% ids[!is.na(scores)]
  rbind(
    counts(step, paste("At least one valid", measure), ids[observed]),
    counts(step, paste("No valid", measure), ids[!observed])
  )
}

if (sys.nframe() == 0L) main()
