# Post hoc sensitivity analysis for Supplementary Table S4.
# Restore eligible first-day cases without changing any main-cohort outcome.
include_first_day <- function(d) {
  add <- d$at_risk & !d$pre_icu_positive & is.finite(d$first_day_positive_hour)
  stopifnot(!any(add & d$confirmed))
  keep <- (d$confirmed & !is.na(d$outcome)) | add
  result <- d[keep, , drop = FALSE]
  result$outcome[add[keep]] <- 1L
  result
}

# Use the enlarged patient pool for both definitions when estimating their
# difference. In each draw the original outcomes use only the original stays.
first_day_panel <- function(d, markers, reference, paired = FALSE, B = 10000L, seed = 20261205L) {
  original <- d$confirmed
  expanded_samples <- lapply(markers, function(m) marker_sample(d, m, numeric()))
  original_samples <- lapply(markers, function(m) {
    marker_sample(d[original, , drop = FALSE], m, numeric())
  })
  estimate <- function(samples, frequency) {
    result <- vapply(samples, center_adjusted_auc, numeric(1), frequency = frequency)
    if (paired) result <- c(result, result[1L] - result[2L])
    result
  }
  names_out <- if (paired) c(markers, "pre_minus_post_car") else markers
  i <- seq_along(names_out)
  reference <- reference[match(names_out, reference$marker), , drop = FALSE]
  stopifnot(!anyNA(reference$estimate))

  index <- match(d$patient, sort(unique(d$patient)))
  fit <- patient_bootstrap(length(unique(index)), function(n) {
    frequency <- n[index]
    expanded <- estimate(expanded_samples, frequency)
    strict <- estimate(original_samples, frequency[original])
    c(expanded, expanded - strict)
  }, B, seed)
  stopifnot(all(abs(fit$t0[i] - fit$t0[length(i) + i] - reference$estimate) < 1e-12))
  interval <- function(columns) {
    vapply(columns, function(j) percentile_interval(fit$t[, j], B), numeric(2))
  }
  expanded_ci <- interval(i)
  change_ci <- interval(length(i) + i)

  summary <- do.call(rbind, lapply(expanded_samples, function(s) {
    data.frame(revised_stays = length(s$idx), revised_patients = s$patients,
               revised_events = sum(s$events), revised_auc_sites = sum(s$estimable),
               revised_cases_in_auc = sum(s$events[s$estimable]))
  }))
  if (paired) summary <- rbind(summary, summary[1L, ])
  data.frame(marker = names_out,
             original_stays = reference$n_stays, original_patients = reference$n_patients,
             original_events = reference$events, original_auc = reference$estimate,
             original_low = reference$lower95, original_high = reference$upper95,
             summary, revised_auc = fit$t0[i], revised_low = expanded_ci[1L, ],
             revised_high = expanded_ci[2L, ], change = fit$t0[length(i) + i],
             change_lower95 = change_ci[1L, ], change_upper95 = change_ci[2L, ],
             valid_replicates = colSums(is.finite(fit$t[, length(i) + i, drop = FALSE])))
}

first_day_analysis <- function(cohort, main_auc) {
  expanded <- include_first_day(cohort)
  paired <- is.finite(expanded$pre_car) & is.finite(expanded$post_car)
  panels <- list(all = expanded, no_preoperative_CAR = expanded[!is.finite(expanded$pre_car), ],
                 both_CAR = expanded[paired, ])
  auc <- do.call(rbind, lapply(names(panels), function(panel) {
    analyses <- switch(panel, all = c("secondary_preoperative", "primary_early_icu"),
                       no_preoperative_CAR = "subgroup_early_icu_without_preoperative",
                       both_CAR = "secondary_paired")
    markers <- if (panel == "no_preoperative_CAR") "post_car" else c("pre_car", "post_car")
    reference <- main_auc[main_auc$analysis %in% analyses, ]
    data.frame(panel, first_day_panel(panels[[panel]], markers, reference, paired = panel == "both_CAR"))
  }))

  day1 <- !expanded$confirmed
  counts <- data.frame(original_stays = sum(!day1), original_events = sum(!day1 & expanded$outcome == 1L),
                       revised_stays = nrow(expanded), revised_events = sum(expanded$outcome == 1L),
                       added_first_day_cases = sum(day1))
  stopifnot(counts$revised_events == counts$original_events + counts$added_first_day_cases)
  with_early_car <- day1 & is.finite(expanded$post_car)
  # CAR requires both assays. Its measurement time is the later assay timestamp.
  offset <- expanded$post_draw_hours[with_early_car] - expanded$first_day_positive_hour[with_early_car]
  stopifnot(all(is.finite(offset)))
  timing <- data.frame(first_day_cases_with_early_car = length(offset),
                       car_before_first_positive = sum(offset < 0),
                       same_timestamp = sum(offset == 0), car_after_first_positive = sum(offset > 0))
  list(first_day_auc = auc, first_day_counts = counts, first_day_measurement_order = timing)
}
