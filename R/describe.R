# What the figures need from a fit, written as small tables, so that they can be drawn without fit.rds.
#
#   run <- describe_run(open_run("experiments/02_california_location/r02_splines"))   # needs fit.rds
#   read.csv(run$paths$predictive)          # share of the communities per 0.05 of the rate
#   read_record(run$paths$residual_slope)   # how residuals rise with the rate, published and simulated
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

# Data sets of `n` communities that a model generates, one for each draw, and what the records need of them:
# `counts` of bin_counts(); `predicted`, the posterior mean of the rate of each community; and `slopes`, for
# each data set the slope of simulated minus predicted rate over the simulated rate. `parameters(rows)` gives
# the draws of the parameters for these communities, as parameter_draws() does. They are asked for in blocks,
# to save memory.
simulated_rates <- function(parameters, n) {
  rows <- seq_len(n)
  parts <- lapply(unname(split(rows, ceiling(rows / 200))), function(block) {
    draws <- parameters(block)
    predicted <- colMeans(expected_rate(draws))
    rates <- drawn_rate(draws)
    rounded <- round(100 * rates) / 100
    list(predicted = predicted,
         sums = list(counts = bin_counts(rates), rate = rowSums(rounded), square = rowSums(rounded^2),
                     product = drop(rounded %*% predicted)))
  })
  predicted <- unlist(lapply(parts, `[[`, "predicted"))
  sums <- Reduce(function(a, b) Map(`+`, a, b), lapply(parts, `[[`, "sums"))
  covariance <- sums$product - sum(predicted) * sums$rate / n
  variance <- sums$square - sums$rate^2 / n
  # the slope of (rate - predicted) over the rate
  list(counts = sums$counts, predicted = predicted, slopes = 1 - covariance / variance)
}

# The slope of the residuals, published minus predicted, over the published and over the predicted rates. The
# first one rises for every model that does not predict perfectly, because the published rate is on both axes.
# So it means something only next to the same slope in the data sets that the model itself generates,
# `simulated` of simulated_rates(): their mean and the ends of the central interval.
#
# The predictions are the posterior means of the fit to all communities, for the published and the simulated
# rates alike. They are not those of pointwise.csv, which leave out the community that they predict.
slope_record <- function(published, simulated, interval) {
  residual <- published - simulated$predicted
  slope_over <- function(x) cov(residual, x) / var(x)
  ends <- quantile(simulated$slopes, interval_ends(interval), names = FALSE)
  list(over_published = slope_over(published), over_published_simulated = mean(simulated$slopes),
       lower = ends[1], upper = ends[2], over_predicted = slope_over(simulated$predicted))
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

#' Write what the figures and the report need from the fit of a run:
#' - evaluation/predictive.csv: `from`, `to`, `observed` (share of the published rates in this bin),
#'   `predicted`, `lower` and `upper` (mean and interval of this share in data sets that the model generates);
#' - evaluation/residual_slope.json: `over_published`, the slope of published minus predicted rate over the
#'   published rate; `over_published_simulated`, `lower` and `upper`, the mean and the interval of the same
#'   slope in the generated data sets; `over_predicted`, the slope over the predicted rate;
#' - for a model with a location, evaluation/location_effect.csv: `community`, `mean` and `sd` of the effect
#'   of the location on the logit scale.
#' The intervals have the probability `interval` of configs/evaluation.yaml. Needs fit.rds. No other file of
#' the run is changed. Returns the crime_run.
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
  published <- spec$data$published_rate
  interval <- read_settings("evaluation")$interval
  simulated <- withr::with_seed(run$sampling$seed, simulated_rates(parameters, length(published)))
  write_table(share_table(published, simulated$counts, interval), run$paths$predictive)
  write_record(slope_record(published, simulated, interval), run$paths$residual_slope)
  open_run(run$folder)
}
