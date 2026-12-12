# Project: Frailty Trajectories Before and After Incident Cancer in the Health Professionals Follow-up Study
# Author: Nemo Zhou
# Reconstruct only nAHEIXX_noal from the nine HPFS dietary assessments.
# Use current fixed-width files and the original SAS food lists. Keep daily
# intakes and component points for review before linking to FI in step 08.

main <- function() {
  # 1. Settings
  root <- Sys.getenv("HPFS_RAW_ROOT", "/n/lab_storage/hpnh")
  project <- path.expand(Sys.getenv("HPFS_PROJECT_ROOT", "~/Frailty"))
  data_dir <- file.path(project, "Data")
  qdata <- file.path(root, "HPFS/Qdata")
  macros <- file.path(root, "ReadMacros/HPFS")
  reference <- file.path(qdata, "hp_dietary_score/AHEI")
  dtf <- file.path(qdata, "hp_dat_dtf")
  cycles <- sprintf("%02d", seq(1986, 2018, 4) %% 100)
  releases <- c("040925", "040925", "040825", "032426", "031926",
                "031826", "032426", "031926", "031926")
  trans <- c("trnss86n", "trnss90n", "trnss94n", "trn0098n", "trn0202n",
             "trn0706n", "trn1110n", "trn1114n", NA_character_)

  # 2. Early meat intakes are already in servings per day.
  meat_names <- paste0("rmea", cycles[1:5], "t")
  meat_layout <- input_layout(macros, "h86_tf", meat_names)
  if (!all(meat_layout$start[-1] == seq(373, 393, 5)) ||
      !all(meat_layout$width[-1] == 5 & meat_layout$digits[-1] == 2)) {
    stop("Review the h8606_tf meat layout.")
  }
  meat <- read_fields(file.path(dtf, "h8606_tf"), meat_layout)
  results <- list()
  for (i in seq_along(cycles)) {
    yy <- cycles[i]
    prefix <- paste0("h", yy)
    questionnaire <- if (i <= 4) paste0(prefix, "_dt") else paste0("hp", yy)
    program <- file.path(if (yy == "18") file.path(reference, "Feb092023") else reference,
                         paste0("ahei", yy, "hpfs.sas"))
    message("Cycle ", yy, " release ", releases[i], " using ", program)
    foods <- food_lists(program, yy)
    dd <- file.path(macros, "dd", paste0(questionnaire, ".sas.dd"))
    fields <- questionnaire_layout(dd, unique(foods$field))
    ffq <- read_fields(file.path(qdata, "hp_dat_qqf", questionnaire), fields)

    # 3. As in the SAS merge, retain the nutrient cohort before ranking sodium.
    base <- file.path(dtf, paste0(prefix, "_.", releases[i]))
    variables <- paste0(c("calor", "poly", "omega", "na"), yy, "n")
    if (yy != "18") variables <- c(variables, trans[i])
    nutrients <- read_fields(paste0(base, ".nts"),
                             input_layout(macros, paste0(prefix, "_nts"), variables))
    adjusted <- read_fields(paste0(base, ".ant"),
                            input_layout(macros, paste0(prefix, "_ant"), paste0("whgrn", yy, "a")))
    f <- link_ids(nutrients$id, ffq$id, "FFQ")
    a <- link_ids(nutrients$id, adjusted$id, "adjusted nutrients")
    x <- data.frame(id = nutrients$id, cycle = yy, calories = nutrients[[2]],
                    poly_g = nutrients[[3]], omega_g = nutrients[[4]],
                    sodium_mg = nutrients[[5]], grains_g = adjusted[[2]][a],
                    trans_g = if (yy == "18") NA_real_ else nutrients[[6]],
                    has_ffq = !is.na(f))
    for (group in unique(foods$group)) {
      items <- foods[foods$group == group, ]
      codes <- as.matrix(ffq[f, items$field, drop = FALSE])
      # SAS SUM(0, ...) ignores blanks and returns zero for all missing items.
      servings <- matrix(c(0, .07, .14, .43, .79, 1, 2.5, 4.5, 6, NA)[codes + 1],
                         nrow = nrow(x))
      x[[group]] <- rowSums(sweep(servings, 2, items$weight, "*"), na.rm = TRUE)
      x[[paste0(group, "_missing_items")]] <- rowSums(is.na(servings))
    }
    x$ssb_juice <- x$ssb + x$juice
    if (i <= 5) {
      m <- link_ids(x$id, meat$id, "food groups")
      x$meat <- meat[[meat_names[i]]][m]
      x$meat_missing_items <- as.integer(is.na(x$meat))
    }
    x$meat[is.na(x$meat)] <- 0
    # 4. Compare with the historical score only after independent reconstruction.
    scored <- score_components(x, yy)
    # The dated SAS scores match the food definitions used for 2014 and 2018.
    score_dir <- if (yy %in% c("14", "18")) file.path(reference, "Feb092023") else reference
    historical <- haven::read_sas(file.path(score_dir, paste0("hnahei", yy, "l.sas7bdat")),
                                  col_select = c("id", paste0("nAHEI", yy, "_noal")))
    compare_scores(scored, historical, yy)
    results[[yy]] <- scored
  }

  # 5. Publish the complete series only after all nine checks finish.
  panel <- do.call(rbind, results)
  rownames(panel) <- NULL
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(data_dir, "AHEI_longitudinal_1986_2018.rds")
  tmp <- tempfile(tmpdir = data_dir)
  on.exit(unlink(tmp))
  saveRDS(panel, tmp)
  if (!file.rename(tmp, target)) stop("Unable to save AHEI.")
  message("Saved ", target)
  invisible(target)
}

# Read group membership from the year-specific SAS text without executing SAS.
food_lists <- function(path, yy) {
  sas <- tolower(paste(readLines(path, warn = FALSE, encoding = "latin1"), collapse = "\n"))
  sas <- gsub("(?s)/\\*.*?\\*/", " ", sas, perl = TRUE)
  sas <- gsub("(?m)^\\s*\\*[^;]*;", " ", sas, perl = TRUE)
  capture <- function(pattern) {
    hits <- regmatches(sas, gregexpr(pattern, sas, perl = TRUE))[[1]]
    if (length(hits) != 1) stop("Check ", path, " for ", pattern)
    trimws(sub(pattern, "\\1", hits, perl = TRUE))
  }
  array_names <- function(label) {
    pattern <- paste0("array\\s+", label, yy, "\\s*[({]\\s*\\*\\s*[)}]([^;]+);")
    strsplit(capture(pattern), "\\s+")[[1]]
  }
  raw <- array_names("old")
  converted <- array_names("new")
  if (length(raw) != length(converted)) stop("Mismatched FFQ arrays in ", path)
  # Check every raw response category before applying the frequency scale.
  compact <- gsub("\\s+", "", sas)
  values <- c("0", "0.07", "0.14", "0.43", "0.79", "1", "2.5", "4.5", "6", ".")
  for (code in 0:9) {
    rule <- paste0("old", yy, "(i)=", code, "thennew", yy, "(i)=", values[code + 1], ";")
    if (!grepl(rule, compact, fixed = TRUE)) stop("Review FFQ conversion in ", path)
  }
  sum_terms <- function(name) {
    pattern <- paste0("\\b", name, "\\s*=\\s*sum\\s*\\(([^)]*)\\)\\s*;")
    trimws(strsplit(capture(pattern), ",")[[1]])
  }
  components <- c(paste0(c("meatai","nuti","ssbi","tvegi","ppolyi","trani","omegi","wgi"), yy),
                  paste0("frti", yy, "a"), paste0("na", yy, "s"))
  if (!identical(sort(sum_terms(paste0("nahei", yy, "_noal"))), sort(components)) ||
      !grepl("proc\\s+rank\\s+groups?\\s*=\\s*11", sas) ||
      (yy == "18" && !grepl("trani18\\s*=\\s*10\\s*;", sas))) {
    stop("Review SAS scoring in ", path)
  }
  groups <- c(vegetables = "tveg", fruit = "fruit", nuts = "nut", juice = "frtjc", ssb = "ssb")
  if (yy %in% c("06", "10", "14", "18")) groups["meat"] <- "rmea"
  lists <- list()
  for (group in names(groups)) {
    terms <- sum_terms(paste0(groups[group], yy, if (group == "meat") "t" else ""))
    if (terms[1] != "0") stop("Check missing food rule for ", group, " in ", path)
    terms <- terms[-1]
    if (group == "ssb") {
      juice <- terms == paste0("frtjc", yy)
      if (sum(juice) != 1) stop("Check fruit juice in ", path)
      terms <- terms[!juice]
    }
    weight <- rep(1, length(terms))
    # Convert SAS serving aliases back to the corresponding FFQ array entries.
    for (j in which(!terms %in% converted)) {
      alias <- terms[j]
      pattern <- paste0("\\b", alias, "\\s*=\\s*([^;]+);")
      formula <- gsub("\\s+", "", capture(pattern))
      item <- sub("[*/].*$", "", formula)
      factor <- substring(formula, nchar(item) + 1)
      weight[j] <- switch(factor, "/2" = .5, "*0.5" = .5, "*0.33" = .33,
                          "*0.11" = .11, "*(5/3)" = 5/3,
                          stop("Unknown adjustment ", formula, " in ", path))
      terms[j] <- item
    }
    fields <- raw[match(terms, converted)]
    if (anyNA(fields)) stop("Unmapped food in ", path, " ", group)
    lists[[group]] <- data.frame(group = group, field = fields, weight = weight)
  }
  do.call(rbind, lists)
}


# Decode one-based positions. An overlay points to existing bytes.
questionnaire_layout <- function(path, fields) {
  lines <- tolower(readLines(path, warn = FALSE, encoding = "latin1"))
  pattern <- "^\\s*([a-z0-9_.]+)\\s+[a-z]+\\s*(\\d+)(.*)"
  hits <- regmatches(lines, regexec(pattern, lines, perl = TRUE))
  rows <- do.call(rbind, hits[lengths(hits) > 0])
  token <- sub("\\s.*$", "", trimws(rows[, 4]))
  keep <- !startsWith(token, "@")
  token <- token[keep]
  layout <- data.frame(field = rows[keep, 2], start = NA_integer_,
                       width = as.integer(rows[keep, 3]), digits = 0L)
  position <- 1L
  for (i in seq_len(nrow(layout))) {
    if (grepl("^[0-9]+(-[0-9]+)?$", token[i])) {
      position <- as.integer(sub("-.*$", "", token[i]))
    }
    layout$start[i] <- position
    position <- position + layout$width[i]
  }
  if (!"id" %in% layout$field && startsWith(basename(path), "hp")) {
    layout <- rbind(data.frame(field = "id", start = 41, width = 6, digits = 0), layout)
  }
  wanted <- c("id", fields)
  missing <- setdiff(wanted, layout$field)
  if (length(missing)) stop(path, " missing ", paste(missing, collapse = ", "))
  layout <- layout[match(wanted, layout$field), ]
  if (any(layout$width[-1] != 1)) stop("Check FFQ response widths in ", path)
  layout
}

input_layout <- function(macros, name, fields) {
  path <- file.path(macros, "input", name, paste0(name, ".input"))
  source_text <- tolower(paste(readLines(path, warn = FALSE, encoding = "latin1"), collapse = " "))
  source_text <- gsub("/\\*.*?\\*/", " ", source_text, perl = TRUE)
  layout <- data.frame(field = "id", start = 1, width = 6, digits = 0)
  for (field in fields) {
    pattern <- paste0("@\\s*(\\d+)\\s+", field, "\\s+:?\\s*(\\d+)\\.(\\d*)\\s*;")
    hits <- regmatches(source_text, gregexpr(pattern, source_text, perl = TRUE))[[1]]
    if (length(hits) != 1) stop("Check layout of ", field, " in ", path)
    parts <- regmatches(hits, regexec(pattern, hits, perl = TRUE))[[1]]
    layout <- rbind(layout, data.frame(field = field, start = as.integer(parts[2]),
                                       width = as.integer(parts[3]), digits = as.integer(paste0("0", parts[4]))))
  }
  layout
}

read_fields <- function(path, layout) {
  lines <- readLines(path, warn = FALSE)
  Encoding(lines) <- "bytes"
  if (!length(lines) || max(nchar(lines, type = "bytes")) < max(layout$start + layout$width - 1)) {
    stop("Empty or short records in ", path)
  }
  values <- list()
  for (i in seq_len(nrow(layout))) {
    field <- layout$field[i]
    start <- layout$start[i]
    raw <- trimws(substr(lines, start, start + layout$width[i] - 1))
    raw[raw %in% c("", ".")] <- NA_character_
    number <- suppressWarnings(as.numeric(raw))
    if (any(!is.na(raw) & !is.finite(number))) stop("Invalid numeric field ", field, " in ", path)
    # SAS w.d implies decimal places only when there is no explicit point.
    implied <- !is.na(raw) & !grepl(".", raw, fixed = TRUE)
    number[implied] <- number[implied] / 10^layout$digits[i]
    values[[field]] <- number
  }
  x <- as.data.frame(values)
  if (anyNA(x$id) || any(x$id != trunc(x$id))) stop("Check IDs in ", path)
  duplicates <- duplicated(x$id)
  if (any(duplicates)) message(path, " first.id removes ", sum(duplicates), " repeats")
  x[!duplicates, , drop = FALSE]
}

link_ids <- function(ids, other, label) {
  index <- match(ids, other)
  if (all(is.na(index))) stop("No matching IDs for ", label)
  cat(label, "unmatched nutrient records", sum(is.na(index)), "\n")
  index
}

score_components <- function(x, yy) {
  # SAS missing numeric comparisons give zero for beneficial nutrients
  # and ten for trans fat. In 2018 the trans-fat score is fixed at ten.
  points <- function(value, missing = 0) {
    value[is.na(value)] <- missing
    pmin(10, pmax(0, value))
  }
  energy <- x$calories
  energy[energy == 0] <- NA_real_
  x$pufa_pct <- (x$poly_g - x$omega_g) * 900 / energy
  x$trans_pct <- x$trans_g * 900 / energy
  x$omega_mg <- x$omega_g * 1000
  ranks <- rank(x$sodium_mg, ties.method = "average", na.last = "keep")
  x$sodium_group <- floor(11 * ranks / (sum(!is.na(x$sodium_mg)) + 1))
  scores <- data.frame(
    vegetables_points = points(x$vegetables / .5),
    fruit_points = points(x$fruit / .4),
    grains_points = points(x$grains_g / 9),
    nuts_points = points(x$nuts / .1),
    ssb_juice_points = points(10 - x$ssb_juice / .1),
    # Use the complete later formula also in 1986.
    meat_points = points(ifelse(x$meat <= .07, 10, (1.5 - x$meat) / .143)),
    pufa_points = points((x$pufa_pct - 2) / .8),
    trans_points = if (yy == "18") 10 else points((4 - x$trans_pct) / .35, 10),
    omega_points = points(x$omega_mg / 25),
    sodium_points = 10 - x$sodium_group
  )
  x$ahei_noal <- rowSums(scores, na.rm = TRUE)
  if (any(!is.finite(x$ahei_noal) | x$ahei_noal < 0 | x$ahei_noal > 100)) {
    stop("AHEI outside 0 to 100 in ", yy)
  }
  cbind(x, scores)
}

compare_scores <- function(x, historical, yy) {
  ids <- as.integer(as.character(historical$id))
  if (anyNA(ids) || anyDuplicated(ids)) stop("Check historical IDs in ", yy)
  idx <- link_ids(x$id, ids, "historical AHEI")
  observed <- x$ahei_noal
  reference <- historical[[2]][idx]
  delta <- observed - reference
  if (all(is.na(delta))) stop("No comparable historical scores in ", yy)
  cat("Cycle", yy, "historical only", sum(!ids %in% x$id),
      "historical missing", sum(is.na(historical[[2]])), "\n")
  print(c(n = length(observed), missing = sum(is.na(observed)), mean = mean(observed),
          sd = sd(observed), quantile(observed)))
  print(colSums(is.na(x)))
  missing_items <- grep("_missing_items$", names(x))
  cat("Records with missing items by food group\n")
  print(colSums(x[missing_items] > 0))
  # Isolate the expected 1986 change without constructing another index.
  expected <- rep(0, nrow(x))
  if (yy == "86") {
    old_meat <- ifelse(x$meat <= .07, 0, pmax(0, 10 - x$meat / .15))
    expected <- x$meat_points - old_meat
  }
  residual <- delta - expected
  print(c(compared = sum(!is.na(delta)), different = sum(abs(delta) > 1e-6, na.rm = TRUE),
          mean_difference = mean(delta, na.rm = TRUE), mean_absolute = mean(abs(delta), na.rm = TRUE),
          maximum_absolute = max(abs(delta), na.rm = TRUE),
          mean_meat_change = mean(expected[!is.na(delta)]),
          residual_differences = sum(abs(residual) > 1e-6, na.rm = TRUE),
          mean_absolute_residual = mean(abs(residual), na.rm = TRUE)))
  if (any(abs(residual) > 1e-6, na.rm = TRUE)) {
    message("Review residual differences in ", yy, " and nutrient releases before analysis.")
  }
}

if (sys.nframe() == 0L) main()
