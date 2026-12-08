# Study cohort, laboratory windows and CAM-ICU outcomes.
epoch <- function(x) {
  if (inherits(x, "POSIXt")) return(as.numeric(x))
  str <- sub("( UTC|Z)$", "", sub("T", " ", as.character(x), fixed = TRUE))
  as.numeric(as.POSIXct(str, format = "%Y-%m-%d %H:%M:%OS", tz = "UTC"))
}

flag <- function(x) {
  x <- tolower(trimws(x))
  stopifnot(all(is.na(x) | x %in% c("", "true", "false")))
  ifelse(is.na(x) | x == "", NA, x == "true")
}

normalize_cam <- function(x) {
  x <- tolower(trimws(x))
  x[is.na(x) | !x %in% c("positive", "negative", "unmeasurable")] <- "other"
  x
}

cam_points <- function(times, status) {
  if (!length(times)) return(data.frame(time = numeric(), state = character()))
  unique_times <- sort(unique(times))
  grouped <- split(status, match(times, unique_times))
  state <- vapply(grouped, function(states) {
    # For follow-up, a positive entry has priority at the same timestamp.
    if (any(states == "positive")) return("positive")
    if (length(unique(states)) == 1L) states[1L] else "conflict"
  }, character(1))
  data.frame(time = unique_times, state = unname(state))
}

baseline <- function(times, status, admit, landmark) {
  in_icu <- times >= admit & times <= landmark
  last <- max(c(-Inf, times[in_icu]))
  last_states <- unique(status[in_icu & times == last])
  if (!length(last_states)) last_states <- "no_record"
  if (length(last_states) > 1L) last_states <- "conflict"
  positive <- status == "positive"
  first_positive <- min(c(Inf, times[in_icu & positive]))
  c(prior_positive = any(times <= landmark & positive),
    pre_icu_positive = any(times < admit & positive),
    first_day_positive_hour = if (is.finite(first_positive)) (first_positive - admit) / 3600 else NA_real_,
    last_negative = last_states == "negative",
    last3h = last_states == "negative" && last >= landmark - 3 * 3600)
}

endpoint <- function(times, status, landmark, end) {
  use <- times > landmark & times <= end
  points <- cam_points(times[use], status[use])
  observed_pos <- any(points$state == "positive")
  other <- any(points$state %in% c("other", "conflict"))
  observed_neg <- any(points$state == "negative") && !other
  outcome <- if (observed_pos) 1L else if (observed_neg) 0L else NA_integer_
  c(outcome = outcome, followup_h = (end - landmark) / 3600,
    evaluable_screens = sum(points$state %in% c("positive", "negative")),
    no_screen = nrow(points) == 0L,
    unable_only = nrow(points) > 0L && all(points$state == "unmeasurable"))
}

car_values <- function(labs, n_stays, admit) {
  labs$marker <- tolower(trimws(labs$field_name))
  unit <- tolower(gsub("[[:space:]]+", "", labs$unit))
  value <- suppressWarnings(as.numeric(labs$lab_value))
  outside <- flag(labs$exceeded_range)
  keep_value <- is.finite(value) & !is.na(outside) & !outside
  stopifnot(all(labs$marker %in% c("crp", "albumin")))
  val <- rep(NA_real_, nrow(labs))
  valid <- which(keep_value & labs$marker == "crp" & value >= 0 & unit %in% c("mg/l", "mg/dl"))
  val[valid] <- ifelse(unit[valid] == "mg/dl", 10 * value[valid], value[valid])
  valid <- which(keep_value & labs$marker == "albumin" & value > 0 & unit %in% c("g/l", "g/dl"))
  val[valid] <- ifelse(unit[valid] == "g/l", value[valid] / 10, value[valid])
  scores <- matrix(NA_real_, nrow = n_stays, ncol = 4L,
                   dimnames = list(NULL, c("pre_crp", "pre_albumin", "post_crp", "post_albumin")))
  collected <- scores
  if (nrow(labs)) {
    order_rows <- order(labs$idx, labs$marker, labs$time)
    labs <- labs[order_rows, , drop = FALSE]
    val <- val[order_rows]
    new_group <- c(TRUE, diff(labs$idx) != 0L | diff(labs$time) != 0 |
                        labs$marker[-1L] != labs$marker[-nrow(labs)])
    groups <- split(seq_along(val), cumsum(new_group))
    retained <- vapply(groups, function(g) {
      if (all(is.finite(val[g])) && length(unique(val[g])) == 1L) g[1L] else NA_integer_
    }, integer(1))
    for (j in retained[!is.na(retained)]) {
      idx <- labs$idx[j]
      label <- paste(if (labs$time[j] < admit[idx]) "pre" else "post", labs$marker[j], sep = "_")
      # Rows are time-ordered within each stay and analyte.
      if (labs$time[j] < admit[idx] || is.na(scores[idx, label])) {
        scores[idx, label] <- val[j]
        collected[idx, label] <- labs$time[j]
      }
    }
  }
  pre <- scores[, "pre_crp"] / scores[, "pre_albumin"]
  post <- scores[, "post_crp"] / scores[, "post_albumin"]
  data.frame(pre_car = replace(pre, !is.finite(pre), NA_real_),
             post_car = replace(post, !is.finite(post), NA_real_),
             pre_draw_hours = (pmax(collected[, "pre_crp"], collected[, "pre_albumin"]) - admit) / 3600,
             post_draw_hours = (pmax(collected[, "post_crp"], collected[, "post_albumin"]) - admit) / 3600,
             pre_same_draw = collected[, "pre_crp"] == collected[, "pre_albumin"],
             post_same_draw = collected[, "post_crp"] == collected[, "post_albumin"])
}

cohort_from_extract <- function(rows) {
  columns <- c("kind", "study_stay_id", "study_patient_id", "site", "in_time", "out_time",
               "age", "icu_mortality", "previous_day_surgery", "event_time", "camicu_score",
               "field_name", "lab_value", "unit", "exceeded_range", "export_rows")
  stopifnot(all(columns %in% names(rows)), nrow(rows) > 0L,
            all(as.double(rows$export_rows) == nrow(rows)),
            all(rows$kind %in% c("A", "C", "L")), all(nzchar(rows$study_stay_id)))
  a <- rows[rows$kind == "A", ]
  stay <- a$study_stay_id
  admit <- epoch(a$in_time)
  exit <- epoch(a$out_time)
  if (any(nzchar(a$out_time) & !is.finite(exit))) stop("A recorded ICU exit timestamp cannot be parsed")
  landmark <- admit + 24 * 3600
  end <- pmin(exit, admit + 168 * 3600)
  exit_invalid <- !is.na(exit) & exit < admit
  at_risk <- !is.na(exit) & exit > landmark
  previous_day <- flag(a$previous_day_surgery)
  age <- as.numeric(a$age)
  stopifnot(nrow(a) > 0L, !anyDuplicated(stay), all(nzchar(a$study_patient_id)),
            all(nzchar(a$site)), all(is.finite(admit)), !anyNA(previous_day),
            all(is.finite(age) & age >= 18))
  events <- rows[rows$kind != "A", ]
  events$idx <- match(events$study_stay_id, stay)
  events$time <- epoch(events$event_time)
  stopifnot(!anyNA(events$idx), !anyNA(events$time), all(at_risk[events$idx]))
  cams <- events[events$kind == "C", ]
  ci <- cams$idx
  stopifnot(all(cams$time >= admit[ci] - 8 * 86400 & cams$time <= end[ci]))
  cams$state <- normalize_cam(cams$camicu_score)
  cam_rows <- split(seq_len(nrow(cams)), factor(ci, levels = seq_along(stay)))

  base <- t(vapply(seq_along(stay), function(i) {
    idx <- cam_rows[[i]]
    baseline(cams$time[idx], cams$state[idx], admit[i], landmark[i])
  }, c(prior_positive = 0, pre_icu_positive = 0, first_day_positive_hour = NA_real_,
       last_negative = 0, last3h = 0)))
  follow <- t(vapply(seq_along(stay), function(i) {
    if (!at_risk[i]) return(rep(NA_real_, 5L))
    idx <- cam_rows[[i]]
    endpoint(cams$time[idx], cams$state[idx], landmark[i], end[i])
  }, c(outcome = 0, followup_h = 0, evaluable_screens = 0, no_screen = 0, unable_only = 0)))
  confirmed <- at_risk & !base[, "prior_positive"] & base[, "last_negative"]
  labs <- events[events$kind == "L", ]
  li <- labs$idx
  day_start <- floor(admit / 86400) * 86400
  valid_pre <- labs$time >= day_start[li] - 7 * 86400 & labs$time < day_start[li] &
               !previous_day[li]
  valid_post <- labs$time >= admit[li] & labs$time <= landmark[li]
  stopifnot(all(valid_pre | valid_post))
  data.frame(stay = stay, patient = a$study_patient_id, site = a$site, admitted = admit, age = age,
             icu_mortality = flag(a$icu_mortality), exit_known = !is.na(exit),
             exit_invalid = exit_invalid, at_risk = at_risk,
             stay48h = !is.na(exit) & exit >= admit + 48 * 3600,
             prior_positive = as.logical(base[, "prior_positive"]),
             pre_icu_positive = as.logical(base[, "pre_icu_positive"]),
             first_day_positive_hour = base[, "first_day_positive_hour"],
             confirmed = confirmed,
             confirmed_last3h = at_risk & !base[, "prior_positive"] & base[, "last3h"],
             car_values(labs, length(stay), admit), follow, row.names = NULL)
}
