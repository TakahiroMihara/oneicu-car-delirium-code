# A full, unsmoothed empirical AUC. Controls and cases are supplied explicitly
# to keep higher CAR as the event direction even in small bootstrap samples.
site_auc <- function(controls, cases) {
  if (!length(controls) || !length(cases)) return(NA_real_)
  as.numeric(pROC::auc(controls = controls, cases = cases, direction = "<", quiet = TRUE))
}

# The indices refer to patients. Each statistic maps patient multiplicities back
# to all of their eligible stays, using the same draw for all markers and sites.
patient_bootstrap <- function(n, statistic, B, seed) {
  if (!n) {
    point <- statistic(integer())
    return(list(t0 = point, t = matrix(rep(point, B), nrow = B, byrow = TRUE)))
  }
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  evaluate <- function(patients, indices) statistic(tabulate(indices, nbins = length(patients)))
  boot::boot(seq_len(n), evaluate, R = B, sim = "ordinary", stype = "i", simple = TRUE)
}

# Order of the four cell frequencies: TP, FP, FN, TN. The first factor level is
# a CAM-ICU positive stay. Precision for the negative level is the NPV.
threshold_metrics <- local({
  truth <- factor(c("positive", "negative", "positive", "negative"),
                  levels = c("positive", "negative"))
  test <- factor(c("positive", "positive", "negative", "negative"), levels = levels(truth))
  function(cells, predictive = FALSE) {
    sensitivity <- if (sum(cells[c(1L, 3L)]) > 0)
      yardstick::sens_vec(truth, test, case_weights = cells, event_level = "first") else NA_real_
    specificity <- if (sum(cells[c(2L, 4L)]) > 0)
      yardstick::spec_vec(truth, test, case_weights = cells, event_level = "first") else NA_real_
    if (!predictive) return(c(sensitivity, specificity))
    ppv <- if (sum(cells[1:2]) > 0)
      yardstick::precision_vec(truth, test, case_weights = cells, event_level = "first") else NA_real_
    npv <- if (sum(cells[3:4]) > 0)
      yardstick::precision_vec(truth, test, case_weights = cells, event_level = "second") else NA_real_
    c(sensitivity, specificity, ppv, npv)
  }
})

# For each marker, keep only stays with that measurement. The bootstrap below
# draws patients from the eligible population before this marker-specific step.
marker_sample <- function(d, marker, cuts) {
  idx <- which(is.finite(d[[marker]]))
  sites <- split(idx, d$site[idx])
  by_site <- lapply(sites, function(i) {
    list(cases = i[d$outcome[i] == 1L], controls = i[d$outcome[i] == 0L])
  })
  events <- vapply(by_site, function(s) length(s$cases), integer(1))
  estimable <- events > 0L & events < lengths(sites)
  list(marker = marker, idx = idx, sites = by_site, scores = d[[marker]],
       positive = d$outcome[idx] == 1L, above = outer(d[[marker]][idx], cuts, ">="),
       patients = length(unique(d$patient[idx])), estimable = estimable, events = events)
}

# Recalculate within-hospital AUCs and positive-stay weights in every resample.
auc_by_site <- function(sample, frequency) {
  vapply(sample$sites, function(s) {
    cases <- rep.int(sample$scores[s$cases], frequency[s$cases])
    controls <- rep.int(sample$scores[s$controls], frequency[s$controls])
    c(auc = site_auc(controls, cases), cases = length(cases))
  }, c(auc = 0, cases = 0))
}

center_adjusted_auc <- function(sample, frequency) {
  within <- auc_by_site(sample, frequency)
  use <- is.finite(within["auc", ])
  if (!any(use)) return(NA_real_)
  stats::weighted.mean(within["auc", use], within["cases", use])
}

percentile_interval <- function(values, B) {
  values <- values[is.finite(values)]
  if (!length(values) || length(values) < .99 * B || min(values) == max(values)) return(c(NA_real_, NA_real_))
  as.numeric(stats::quantile(values, c(.025, .975), type = 7))
}

four_cells <- function(sample, frequency) {
  n <- frequency[sample$idx]
  cases <- n * sample$positive
  controls <- n * !sample$positive
  tp <- colSums(sample$above * cases)
  fp <- colSums(sample$above * controls)
  rbind(tp = tp, fp = fp, fn = sum(cases) - tp, tn = sum(controls) - fp)
}

fit_panel <- function(d, markers = c("pre_car", "post_car"), cuts = numeric(),
                      paired = FALSE, B = 10000L, seed = 20261205L) {
  stopifnot(all(d$outcome %in% 0:1), !anyNA(d$patient), !anyNA(d$site))
  if (paired) {
    stopifnot(identical(markers, c("pre_car", "post_car")))
    d <- d[is.finite(d$pre_car) & is.finite(d$post_car), , drop = FALSE]
  }
  samples <- lapply(markers, function(m) marker_sample(d, m, cuts))
  meta <- do.call(rbind, lapply(samples, function(s) {
    data.frame(marker = s$marker, metric = c("auc", rep(c("sensitivity", "specificity"), each = length(cuts))),
               threshold = c(NA_real_, cuts, cuts), n_stays = length(s$idx), events = sum(s$events),
               n_patients = s$patients, n_sites = length(s$sites), n_auc_sites = sum(s$estimable),
               auc_event_coverage = sum(s$events[s$estimable]))
  }))
  auc_rows <- which(meta$metric == "auc")
  if (paired) {
    contrast <- meta[auc_rows[1L], ]
    contrast$marker <- "pre_minus_post_car"
    meta <- rbind(meta, contrast)
  }
  estimate <- function(frequency) {
    result <- unlist(lapply(samples, function(s) {
      auc <- center_adjusted_auc(s, frequency)
      if (!length(cuts)) return(auc)
      cells <- four_cells(s, frequency)
      rates <- vapply(seq_along(cuts), function(j) threshold_metrics(cells[, j]), numeric(2L))
      c(auc, rates[1L, ], rates[2L, ])
    }), use.names = FALSE)
    if (paired) result <- c(result, result[auc_rows[1L]] - result[auc_rows[2L]])
    result
  }
  patient <- match(d$patient, sort(unique(d$patient)))
  draws <- patient_bootstrap(length(unique(patient)), function(n) estimate(n[patient]), B, seed)
  limits <- vapply(seq_len(nrow(meta)), function(j) {
    percentile_interval(draws$t[, j], B)
  }, numeric(2L))
  data.frame(meta, estimate = draws$t0, lower95 = limits[1L, ], upper95 = limits[2L, ])
}

# All stays with a known outcome and a measurement at the specified time.
# The four counts are pooled across hospitals; NPV is TN / (TN + FN).
cutoff_estimates <- function(d, fit, cuts) {
  out <- lapply(c("pre_car", "post_car"), function(m) {
    s <- marker_sample(d, m, cuts)
    cells <- four_cells(s, rep.int(1L, nrow(d)))
    rates <- vapply(seq_along(cuts), function(j) threshold_metrics(cells[, j], predictive = TRUE), numeric(4L))
    ci <- function(metric) {
      rows <- fit[fit$marker == m & fit$metric == metric, ]
      rows[match(cuts, rows$threshold), ]
    }
    se <- ci("sensitivity")
    sp <- ci("specificity")
    stopifnot(isTRUE(all.equal(unname(rates[1, ]), se$estimate)),
              isTRUE(all.equal(unname(rates[2, ]), sp$estimate)))
    data.frame(marker = m, cutoff = cuts, tp = cells["tp", ], fp = cells["fp", ],
               fn = cells["fn", ], tn = cells["tn", ], sensitivity = se$estimate,
               sensitivity_lower95 = se$lower95, sensitivity_upper95 = se$upper95,
               specificity = sp$estimate, specificity_lower95 = sp$lower95,
               specificity_upper95 = sp$upper95, ppv = rates[3, ], npv = rates[4, ])
  })
  do.call(rbind, out)
}

# Exclude each contributing hospital in turn and renormalize the weights.
leave_one_out <- function(d, marker, paired_difference = FALSE) {
  if (paired_difference) d <- d[is.finite(d$pre_car) & is.finite(d$post_car), ]
  multiplicity <- rep.int(1L, nrow(d))
  within <- auc_by_site(marker_sample(d, marker, numeric()), multiplicity)
  if (paired_difference) {
    early <- auc_by_site(marker_sample(d, "post_car", numeric()), multiplicity)
    stopifnot(identical(within["cases", ], early["cases", ]))
    within["auc", ] <- within["auc", ] - early["auc", ]
  }
  within <- within[, is.finite(within["auc", ]), drop = FALSE]
  estimates <- vapply(seq_len(ncol(within)), function(i) {
    if (ncol(within) <= 1L) return(NA_real_)
    stats::weighted.mean(within["auc", -i], within["cases", -i])
  }, numeric(1))
  value <- if (any(is.finite(estimates))) range(estimates, na.rm = TRUE) else c(NA_real_, NA_real_)
  data.frame(marker = if (paired_difference) "pre_minus_post_car" else marker,
             n_contributing = ncol(within), minimum = value[1L], maximum = value[2L])
}
