# Optional. Read the authorized site-screen export and write the eligible site
# parameters only to a new file in the controlled OneICU environment.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2L])) stop("Expected screening CSV and a new local parameter file.")
library(data.table)
x <- fread(args[1], na.strings = c("", "NA", "NULL"))
stopifnot(all(c("site","screen_stay","hours_available","assessment_hour") %in% names(x)),
          !anyNA(x$site), !anyNA(x$screen_stay), all(is.finite(x$hours_available)))
per_stay <- x[, {
  stopifnot(uniqueN(hours_available) == 1L)
  total <- floor((hours_available[1L] - 6) / 24)
  stopifnot(total >= 1L)
  blocks <- ceiling((assessment_hour - 6) / 24)
  seen <- unique(blocks[is.finite(blocks) & blocks >= 1 & blocks <= total])
  list(coverage = length(seen) / total)
}, by = .(site, screen_stay)]
selected <- per_stay[, .(coverage = mean(coverage)), by = site][coverage >= 0.8, site]
writeLines(sort(selected), args[2])
