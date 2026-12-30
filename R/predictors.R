# Which predictors a model gets: the ranking of the original project by t-statistic, and a correlation filter.
#
#   us <- load_data("us")
#   rank_predictors(us)                       # every predictor with its score, best first
#   filter_correlated(us, cutoff = 0.7)       # the predictors with no pair correlating more than 0.7
#   predictor_set(us, "filtered")             # "five", "ten" or "filtered": the names for the formula

# every column of the US table but the target, the state and the name
candidate_predictors <- function(us) setdiff(names(us), c("rate", "state", "community"))

#' data.frame(predictor, score), best first. The score is the absolute t value of the slope when the rate, as
#' published, is regressed on this predictor alone.
rank_predictors <- function(us) {
  predictors <- candidate_predictors(us)
  # for a numeric target, this is what filterVarImp computes
  score <- caret::filterVarImp(x = us[predictors], y = us$rate)[[1]]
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
  ranked <- rank_predictors(us)$predictor
  switch(set,
         five = ranked[1:5],
         ten = ranked[1:10],
         filtered = ranked[ranked %in% filter_correlated(us, cutoff)][1:5])
}
