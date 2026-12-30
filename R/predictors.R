# Which predictors a model gets: the ranking of the original project by t-statistic, and a correlation filter.
#
#   us <- load_data("us")
#   rank_predictors(us)                       # every predictor with its score, best first
#   filter_correlated(us, cutoff = 0.7)       # the predictors with no pair correlating more than 0.7
#   predictor_set(us, "filtered")             # "five", "ten" or "filtered": the names for the formula

# Every column of the US table but the target, the state and the name. The California table is refused: its
# positions would count as predictors, and its 278 rows give another ranking than that of the report.
candidate_predictors <- function(us) {
  if (any(c("latitude", "longitude", "east", "north") %in% names(us))) {
    stop("the predictors are ranked and filtered on the US data, not on the California table; ",
         "pass load_data(\"us\")")
  }
  setdiff(names(us), c("rate", "state", "community"))
}

#' data.frame(predictor, score), best first. The score is the absolute t value of the slope when the rate, as
#' published, is regressed on this predictor alone.
rank_predictors <- function(us) {
  predictors <- candidate_predictors(us)
  # the t value from the correlation: what caret::filterVarImp(), used in the report, gets from a regression
  # for each predictor, but in a hundredth of the time. Every model needs the ranking.
  r <- as.vector(cor(us[predictors], us$rate))
  score <- abs(r) * sqrt((nrow(us) - 2) / (1 - r^2))
  best <- order(score, decreasing = TRUE)
  data.frame(predictor = predictors[best], score = score[best])
}

#' The predictors that stay when, of every pair correlating more than `cutoff`, one is removed. The target is
#' not part of the correlation matrix.
filter_correlated <- function(us, cutoff = 0.7) {
  predictors <- candidate_predictors(us)
  removed <- caret::findCorrelation(cor(us[predictors]), cutoff = cutoff, names = TRUE)
  setdiff(predictors, removed)
}

#' The names of a set: the five or ten best of the ranking, or ("filtered") the five best among those that
#' pass the correlation filter at `cutoff`.
predictor_set <- function(us, set, cutoff = read_settings("data")$correlation_cutoff) {
  set <- match.arg(set, c("five", "ten", "filtered"))
  left <- rank_predictors(us)$predictor
  if (set == "filtered") left <- left[left %in% filter_correlated(us, cutoff)]
  needed <- c(five = 5, ten = 10, filtered = 5)[[set]]
  if (length(left) < needed) {
    stop("the set '", set, "' needs ", needed, " predictors, but only ", length(left), " are left")
  }
  left[seq_len(needed)]
}
