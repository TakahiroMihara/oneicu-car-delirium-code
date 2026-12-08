link_background <- function(d, path) {
  b <- utils::read.csv(path, colClasses = "character", fileEncoding = "UTF-8-BOM",
                       na.strings = c("", "NULL", "null"))
  required <- c("study_stay_id", "study_patient_id", "site", "in_time", "age", "female",
                "icu_admission_type", "icu_admission_year", "procedure_codes", "sofa_end", "sofa_total")
  eligible <- which(d$at_risk)
  stopifnot(all(required %in% names(b)), nrow(b) == length(eligible), !anyNA(b$study_stay_id),
            !anyDuplicated(b$study_stay_id), setequal(b$study_stay_id, d$stay[eligible]))
  b <- b[match(d$stay, b$study_stay_id), ]
  stopifnot(all(b$study_patient_id[eligible] == d$patient[eligible]),
            all(b$site[eligible] == d$site[eligible]), all(as.numeric(b$age[eligible]) == d$age[eligible]),
            all(epoch(b$in_time[eligible]) == d$admitted[eligible]),
            all(is.na(b$female) | b$female %in% c("0", "1")))
  d$female <- as.integer(b$female)
  d$admission <- trimws(b$icu_admission_type)
  d$year <- as.integer(b$icu_admission_year)
  d$sofa <- as.numeric(b$sofa_total)
  sofa_end <- epoch(b$sofa_end)
  stopifnot(all(is.na(b$sofa_total) | d$sofa %in% 0:24),
            all(is.na(d$sofa) | (is.finite(sofa_end) & sofa_end > d$admitted + 23 * 3600 &
                                  sofa_end <= d$admitted + 24 * 3600)))
  d$codes <- strsplit(ifelse(is.na(b$procedure_codes), "", b$procedure_codes), "|", fixed = TRUE)
  d
}

surgery_categories <- function(codes, eligible) {
  per_stay <- lapply(codes, function(x) {
    x <- trimws(toupper(stringi::stri_trans_nfkc(x)))
    unique(x[grepl("^K[0-9]{3}", x)])
  })
  prefix <- function(x) as.integer(substr(x, 2L, 4L))
  ranges <- list(musculoskeletal = c(23,144), neuro = c(145,198), chest = c(472,537),
                 heart_vessel_lymph = c(538,628), abdominal = c(630,753), urinary_adrenal = c(754,823))
  within_range <- function(x, r) x >= r[1L] & x <= r[2L]
  families <- lapply(per_stay, prefix)
  flags <- lapply(ranges, function(r) vapply(families, function(x) any(within_range(x, r)), logical(1)))
  any_code <- lengths(per_stay) > 0L
  flags$other_codes_only <- any_code & !Reduce("|", flags)
  flags$no_code <- !any_code
  # Rank exact procedure codes within the six regions, counting each code once per stay.
  pooled <- unlist(per_stay[eligible], use.names = FALSE)
  in_regions <- Reduce("|", lapply(ranges, function(r) within_range(prefix(pooled), r)))
  frequency <- table(pooled[in_regions])
  top <- head(names(frequency)[order(-as.integer(frequency), names(frequency))], 3L)
  for (code in top) {
    flags[[paste0("procedure_", code)]] <- vapply(per_stay, function(x) code %in% x, logical(1))
  }
  flags
}

# Unrounded numeric summaries. Numerators and their denominators are retained separately.
describe_stays <- function(d) {
  pre <- is.finite(d$pre_car)
  post <- is.finite(d$post_car)
  known <- d$confirmed & !is.na(d$outcome)
  available <- list(pre_only = pre & !post, icu_only = !pre & post, both = pre & post, neither = !pre & !post)
  surgery <- surgery_categories(d$codes, known)
  clinical <- c(list(age65 = d$age >= 65, male = d$female == 0L,
                     admission_emergency = d$admission == "emergency",
                     admission_scheduled_surgery = d$admission == "scheduled_surgery",
                     negative21 = d$confirmed_last3h), surgery)
  summary_row <- function(group, measure, n = NA_real_, denominator = NA_real_, q = rep(NA_real_, 3L)) {
    data.frame(group = group, measure = measure, n = n, denominator = denominator,
               q1 = q[1L], median = q[2L], q3 = q[3L])
  }
  distribution <- function(group, measure, values) {
    summary_row(group, measure, q = stats::quantile(values, c(.25, .5, .75), na.rm = TRUE, names = FALSE))
  }
  descriptive <- lapply(names(available), function(g) {
    i <- which(known & available[[g]])
    binary <- lapply(names(clinical), function(m) {
      summary_row(g, m, sum(clinical[[m]][i], na.rm = TRUE), length(i))
    })
    rbind(summary_row(g, "stays", length(i)), summary_row(g, "patients", length(unique(d$patient[i]))),
          distribution(g, "age", d$age[i]), distribution(g, "sofa", d$sofa[i]), do.call(rbind, binary))
  })
  ascertainment <- lapply(names(available), function(g) {
    i <- which(d$confirmed & available[[g]])
    unknown <- i[is.na(d$outcome[i])]
    neg <- i[which(d$outcome[i] == 0L)]
    mortality <- d$icu_mortality[i]
    counts <- c(baseline = length(i), positive = sum(d$outcome[i] == 1L, na.rm = TRUE),
                negative = length(neg), unknown = length(unknown), no_entry = sum(d$no_screen[unknown]),
                unable_only = sum(d$unable_only[unknown]), exit48_unknown = sum(!d$stay48h[unknown]),
                single_negative = sum(d$evaluable_screens[neg] == 1L), death = sum(mortality, na.rm = TRUE),
                death_missing = sum(is.na(mortality)))
    denominators <- rep(length(i), length(counts))
    names(denominators) <- names(counts)
    denominators[c("baseline","exit48_unknown","single_negative","death")] <-
      c(NA_integer_, length(unknown), length(neg), sum(!is.na(mortality)))
    data.frame(group = g, measure = names(counts), n = unname(counts), denominator = unname(denominators))
  })

  stages <- list(first_adult_same_day = rep(TRUE, nrow(d)),
                 exited_by_24h = d$exit_known & !d$exit_invalid & !d$at_risk, at_risk = d$at_risk,
                 prior_positive = d$at_risk & d$prior_positive,
                 last_screen_not_negative = d$at_risk & !d$prior_positive & !d$confirmed,
                 baseline_negative = d$confirmed, unknown_outcome = d$confirmed & is.na(d$outcome),
                 known_outcome = known, either_car = known & (pre | post))
  flow <- do.call(rbind, lapply(names(stages), function(label) {
    i <- which(stages[[label]])
    data.frame(stage = label, stays = length(i), patients = length(unique(d$patient[i])),
               hospitals = length(unique(d$site[i])))
  }))
  years <- d$year[known & !is.na(d$year)]
  year_range <- if (length(years)) range(years) else c(NA_integer_, NA_integer_)
  context <- list(summary_row("known", "pre_car_available", sum(known & pre), sum(known)),
                  summary_row("known", "post_car_available", sum(known & post), sum(known)),
                  summary_row("known", "first_admission_year", year_range[1L]),
                  summary_row("known", "last_admission_year", year_range[2L]),
                  summary_row("known", "missing_k_code", sum(surgery$no_code[known]), sum(known)),
                  summary_row("known", "known_sex", sum(!is.na(d$female[known])), sum(known)),
                  summary_row("known", "known_admission", sum(!is.na(d$admission[known])), sum(known)),
                  summary_row("known", "known_sofa", sum(is.finite(d$sofa[known])), sum(known)))
  for (m in c("pre", "post")) {
    keep <- if (m == "pre") pre else post
    i <- which(known & keep)
    draw_hours <- d[[paste0(m, "_draw_hours")]][i]
    same_draw <- d[[paste0(m, "_same_draw")]][i]
    context <- c(context, list(distribution(m, "followup_hours", d$followup_h[i]),
                 distribution(m, "later_component_hours_from_admission", draw_hours),
                 summary_row(m, "same_timestamp", sum(same_draw), length(i)),
                 summary_row(m, "both_measurements", sum(pre[i] & post[i]), length(i)),
                 summary_row(m, "emergency", sum(d$admission[i] == "emergency", na.rm = TRUE), length(i)),
                 distribution(m, "sofa", d$sofa[i])))
  }
  for (category in c("scheduled_surgery", "emergency")) {
    i <- which(known & d$admission == category)
    context <- c(context, list(summary_row(category, "pre_car_available", sum(pre[i]), length(i)),
                               summary_row(category, "post_car_available", sum(post[i]), length(i))))
  }
  list(selection = flow, characteristics = do.call(rbind, descriptive),
       ascertainment = do.call(rbind, ascertainment), cohort_summary = do.call(rbind, context))
}
