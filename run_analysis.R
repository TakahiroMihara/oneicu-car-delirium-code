# Usage: Rscript --vanilla run_analysis.R MAIN.csv BACKGROUND.csv NEW_OUTPUT_DIRECTORY
run_analysis <- function(main_file, background_file, output, code_dir) {
  for (pkg in c("pROC", "boot", "yardstick", "stringi")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
  }
  if (!all(file.exists(c(main_file, background_file)))) stop("Input export not found.")
  if (file.exists(output)) stop("Choose a new output directory.")
  parent <- dirname(output)
  absolute_parent <- normalizePath(parent, winslash = "/", mustWork = TRUE)
  absolute_target <- file.path(absolute_parent, basename(output))
  if (startsWith(tolower(paste0(absolute_target, "/")), tolower(paste0(code_dir, "/")))) {
    stop("Choose an output directory outside the code directory.")
  }
  # Preserve the supplied path for file operations. Relative paths also work
  # when a Windows locale cannot represent the absolute directory name.
  target <- file.path(parent, basename(output))
  staging <- tempfile(".car-analysis-", tmpdir = parent)
  if (!dir.create(staging, showWarnings = FALSE)) stop("Cannot create output staging directory.")
  staged_files <- character()
  on.exit({
    if (dir.exists(staging)) {
      unlink(staged_files[file.exists(staged_files)])
      unlink(staging, recursive = FALSE)
    }
  }, add = TRUE)
  source(file.path(code_dir, "cohort.R"), local = TRUE, encoding = "UTF-8")
  source(file.path(code_dir, "descriptive.R"), local = TRUE, encoding = "UTF-8")
  source(file.path(code_dir, "estimates.R"), local = TRUE, encoding = "UTF-8")
  source(file.path(code_dir, "first_day.R"), local = TRUE, encoding = "UTF-8")

  rows <- utils::read.csv(main_file, colClasses = "character", na.strings = character(),
                          fileEncoding = "UTF-8-BOM")
  cohort <- link_background(cohort_from_extract(rows), background_file)
  rm(rows)
  results <- describe_stays(cohort)
  baseline <- cohort[cohort$confirmed, ]
  known <- baseline[!is.na(baseline$outcome), ]
  cuts <- 1
  # Sharing the patient draws preserves the sampling frame used in the study.
  all_markers <- fit_panel(known, cuts = cuts)
  auc <- all_markers[all_markers$metric == "auc", ]
  panel <- function(name, x) data.frame(analysis = name, x, row.names = NULL)
  primary <- panel("primary_early_icu", auc[auc$marker == "post_car", ])
  subgroup <- panel("subgroup_early_icu_without_preoperative",
                    fit_panel(known[!is.finite(known$pre_car), ], markers = "post_car"))
  preoperative <- panel("secondary_preoperative", auc[auc$marker == "pre_car", ])
  paired <- panel("secondary_paired", fit_panel(known, paired = TRUE))

  sensitivity <- rbind(panel("stay_at_least_48h", fit_panel(known[known$stay48h, ])),
                       panel("final_negative_21_to_24h", fit_panel(known[known$confirmed_last3h, ])))
  results$auc <- rbind(primary, subgroup, preoperative, paired, sensitivity)
  results$cutoffs <- cutoff_estimates(known, all_markers, cuts)
  results$leave_one_hospital_out <- rbind(leave_one_out(known, "post_car"), leave_one_out(known, "pre_car"),
                                         leave_one_out(known, "pre_car", paired_difference = TRUE))
  results <- c(results, first_day_analysis(cohort, rbind(primary, subgroup, preoperative, paired)))

  # Write all aggregate outputs together only after the analyses finish.
  staged_files <- file.path(staging, paste0(names(results), ".csv"))
  for (i in seq_along(results)) {
    utils::write.csv(results[[i]], staged_files[i], row.names = FALSE, na = "")
  }
  if (file.exists(target) || !file.rename(staging, target)) stop("Cannot save results in the requested directory.")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) stop("Expected MAIN.csv BACKGROUND.csv NEW_OUTPUT_DIRECTORY.")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  code_dir <- normalizePath(dirname(script), winslash = "/", mustWork = TRUE)
  run_analysis(args[1L], args[2L], args[3L], code_dir)
}
