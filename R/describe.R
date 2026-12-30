# What the figures need from a fit, written as small tables, so that they can be drawn without fit.rds.
#
#   run <- describe_run(open_run("experiments/02_california_location/r02_splines"))   # needs fit.rds
#   read.csv(run$paths$predictive)          # share of the communities per 0.05 of the rate
#   read.csv(run$paths$location_effect)     # effect of the position of each community
#
# The scores are the work of evaluate_run(); nothing here depends on them or changes them.

BINS <- 20   # of the rate, each 0.05 wide

# The bin of rates that are rounded to 0.01: 0 to 0.04 is the first, 0.95 to 1 the last
rate_bin <- function(rate) pmin(round(100 * rate) %/% 5, BINS - 1) + 1

# The number of rates in each bin for every row of `rates`, a matrix data sets x communities. Rates drawn from
# a model are rounded first, as the published ones are.
bin_counts <- function(rates) {
  sets <- nrow(rates)
  matrix(tabulate((rate_bin(rates) - 1) * sets + row(rates), sets * BINS), sets)
}

# The share of the `published` rates in each bin, and what `counts` say about it, the counts of simulated data
# sets with as many communities: their mean share and the ends of the central interval of probability
# `interval`
share_table <- function(published, counts, interval) {
  shares <- counts / length(published)
  ends <- apply(shares, 2, quantile, probs = interval_ends(interval), names = FALSE)
  data.frame(from = (seq_len(BINS) - 1) / BINS, to = seq_len(BINS) / BINS,
             observed = bin_counts(t(published))[1, ] / length(published),
             predicted = colMeans(shares), lower = ends[1, ], upper = ends[2, ])
}

# The shares that a model predicts: each draw gives one replicated data set of all communities.
# `parameters(rows)` gives the draws of the parameters for these communities, as parameter_draws() does. They
# are asked for in blocks, to save memory.
predictive_shares <- function(parameters, published, interval) {
  rows <- seq_along(published)
  blocks <- split(rows, ceiling(rows / 200))
  counts <- lapply(blocks, function(block) bin_counts(drawn_rate(parameters(block))))
  share_table(published, Reduce(`+`, counts), interval)
}

# Mean and SD over the draws of the effect of the location on the logit of the mean, for each community: the
# splines or the Gaussian process, which is what is left of the logit without intercept and predictors. `mu`
# is a matrix draws x communities, `draws` has a column b_<predictor> for each coefficient.
location_effect <- function(mu, draws, data) {
  predictors <- intersect(names(data), sub("^b_", "", colnames(draws)))
  x <- rbind(1, t(as.matrix(data[predictors])))
  effect <- qlogis(mu) - unclass(draws)[, paste0("b_", c("Intercept", predictors)), drop = FALSE] %*% x
  data.frame(community = data$community, mean = colMeans(effect), sd = apply(effect, 2, sd))
}

draws_of <- function(fit) posterior::as_draws_matrix(fit)

#' Write the tables that the figures of a fitted run need: evaluation/predictive.csv with the columns `from`,
#' `to`, `observed` (share of the published rates in this bin), `predicted`, `lower` and `upper` (mean and
#' 95 % interval of this share in replicated data sets); and, for a model with a location,
#' evaluation/location_effect.csv with `community`, `mean` and `sd` of the effect of the location on the logit
#' scale. Needs fit.rds. No other file of the run is changed. Returns the crime_run.
describe_run <- function(run) {
  if (!is_fitted(run)) stop(run$label, " is not fitted in ", run$folder)
  fit <- load_fit(run)
  spec <- model_spec(run$model)
  check_same_data(fit, spec)
  prepared <- brms::prepare_predictions(fit)
  parameters <- function(rows) parameter_draws(prepared, rows)
  dir.create(dirname(run$paths$predictive), showWarnings = FALSE)
  if (run$model$location != "none") {
    # brms gives the effects of a Gaussian process only for all communities together
    all_rows <- parameter_draws(prepared)
    parameters <- function(rows) lapply(all_rows, function(x) x[, rows, drop = FALSE])
    write_table(location_effect(all_rows$mu, draws_of(fit), spec$data), run$paths$location_effect)
  }
  shares <- withr::with_seed(run$sampling$seed, {
    predictive_shares(parameters, spec$data$published_rate, read_settings("evaluation")$interval)
  })
  write_table(shares, run$paths$predictive)
  open_run(run$folder)
}
