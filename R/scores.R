# How well a fitted model predicts communities that it has not seen, and the comparison of two models.
#
#   scores <- score_run(fit, spec, read_settings("evaluation"), cores = 4)   # data frame, a row per community
#   sum(scores$score)                                                        # the score that decides
#   kfold_run(fit, spec, folds = 10, seed = 42, cores = 16)                  # the same by cross-validation
#   compare_runs(open_run("r06_hierarchical"), open_run("r01_pooled"), interval = 0.95)
#
# evaluate_run() in R/experiments.R does this for a run folder and writes the records.
#
# The score of a community is the log probability of its published rate, which is rounded to 0.01, under the
# posterior of all other communities. Let p be the probability of the interval of this rate, given one draw,
# and L the likelihood of this community for the same draw, as the fit used it. The posterior without the
# community is proportional to that of the fit divided by L. So the draws get weights proportional to 1 / L,
# smoothed by loo::psis(), and the score is log(sum(weight * p)). L is not p: the beta models have seen the
# density at the rate, moved inside (0, 1). Where a few weights are too large (Pareto k), the model is sampled
# again without the community.

SCORE_COLUMNS <- c("community", "rate", "score", "elpd", "pareto_k", "refitted", "predicted", "lower",
                   "upper")
# what a refit, or a refit without a whole fold, replaces
REFIT_COLUMNS <- c("score", "elpd", "predicted", "lower", "upper")

# --- probabilities

# log(exp(x) + exp(y))
log_sum <- function(x, y) pmax(x, y) + log1p(exp(-abs(x - y)))

# log(colSums(exp(x)))
column_log_sums <- function(x) {
  top <- apply(x, 2, max)
  top + log(colSums(exp(sweep(x, 2, top))))
}

#' Log probability of the published `rate` of each community: of the interval [rate - 0.005, rate + 0.005),
#' [0, 0.005) for 0 and [0.995, 1] for 1. `mu` is a matrix, draws x communities; `phi`, `zoi` (the probability
#' of 0 or 1) and `coi` (that of 1 given one of them) are matrices, too, or one value per draw. Returns a
#' matrix like `mu`.
interval_log_prob <- function(rate, mu, phi, zoi = 0, coi = 0) {
  hundredths <- round(100 * rate)
  if (any(abs(100 * rate - hundredths) > 1e-8 | hundredths < 0 | hundredths > 100)) {
    stop("rate must be as published: 0, 0.01, ..., 1, not moved inside (0, 1)")
  }
  full <- function(x) matrix(x, nrow(mu), ncol(mu))
  phi <- full(phi)
  # The difference of the two tail probabilities at the edges, in the tail where the interval lies: above the
  # mean it is the upper one. The other tail works, too, as a logarithm, but only until its distance to 1
  # underflows. pbeta() has one `lower.tail` for all values, so for the upper tail 1 - rate takes the place of
  # the rate, with the two shapes swapped.
  h <- rep(hundredths, each = nrow(mu))
  swap <- h / 100 > mu
  h <- full(ifelse(swap, 100 - h, h))
  shape1 <- ifelse(swap, 1 - mu, mu) * phi
  shape2 <- ifelse(swap, mu, 1 - mu) * phi
  # edges are whole numbers / 200, so that neighbours have exactly the same one
  high <- pmin(2 * h + 1, 200) / 200
  low <- pmax(2 * h - 1, 0) / 200
  # it warns where even the logarithm underflows; see below
  tail_prob <- function(edge) suppressWarnings(pbeta(edge, shape1, shape2, log.p = TRUE))
  below_high <- tail_prob(high)
  p <- below_high + log(-expm1(pmin(tail_prob(low) - below_high, 0)))
  # Below about exp(-600) pbeta() can fail. Then the density in the middle has to do, at the ends the density
  # at the edge that is not 0 or 1. Such a draw counts only if all others are as bad.
  failed <- which(!is.finite(p))
  middle <- ifelse(h == 0, high, ifelse(h == 100, low, h / 100))[failed]
  p[failed] <- dbeta(middle, shape1[failed], shape2[failed], log = TRUE) + log((high - low)[failed])

  if (identical(zoi, 0)) return(p)
  zoi <- full(zoi)
  coi <- full(coi)
  p <- log1p(-zoi) + p
  zero <- hundredths == 0
  one <- hundredths == 100
  p[, zero] <- log_sum(p[, zero], log(zoi[, zero]) + log1p(-coi[, zero]))
  p[, one] <- log_sum(p[, one], log(zoi[, one]) + log(coi[, one]))
  p
}

# The log-likelihood that the fit used, draws x communities: the density of `response`, the rate in the data
# of the fit. With zero-one inflation 0 and 1 have a probability instead. The same numbers as brms::log_lik(),
# but in blocks of communities and from parameters that are needed anyway.
response_log_lik <- function(response, parameters) {
  draws <- nrow(parameters$mu)
  y <- matrix(response, draws, length(response), byrow = TRUE)
  log_lik <- dbeta(y, parameters$mu * parameters$phi, (1 - parameters$mu) * parameters$phi, log = TRUE)
  if (is.null(parameters$zoi)) return(log_lik)
  ifelse(y == 0, log(parameters$zoi) + log1p(-parameters$coi),
         ifelse(y == 1, log(parameters$zoi) + log(parameters$coi), log1p(-parameters$zoi) + log_lik))
}

# The mean of the rate for every draw, and a rate drawn from every draw
expected_rate <- function(parameters) {
  if (is.null(parameters$zoi)) return(parameters$mu)
  parameters$zoi * parameters$coi + (1 - parameters$zoi) * parameters$mu
}
drawn_rate <- function(parameters) {
  n <- length(parameters$mu)
  rate <- rbeta(n, parameters$mu * parameters$phi, (1 - parameters$mu) * parameters$phi)
  if (!is.null(parameters$zoi)) {
    end <- runif(n) < parameters$zoi
    rate[end] <- as.numeric(runif(sum(end)) < parameters$coi[end])
  }
  matrix(rate, nrow(parameters$mu))
}

rate_log_prob <- function(rate, parameters) {
  if (is.null(parameters$zoi)) return(interval_log_prob(rate, parameters$mu, parameters$phi))
  interval_log_prob(rate, parameters$mu, parameters$phi, parameters$zoi, parameters$coi)
}

# --- from draws to scores. `parameters` is a list of matrices, draws x communities: mu, phi and, with
# zero-one inflation, zoi and coi. `rate` are the published rates, `response` those that the fit has seen.

# The ends of a central interval of probability `interval`
interval_ends <- function(interval) c(1 - interval, 1 + interval) / 2

# Draws of the posterior of all communities -> scores as if each was left out. `log_lik` is the mean over the
# draws of the log-likelihood.
leave_one_out <- function(parameters, rate, response, chain_id, interval, cores = 1) {
  log_lik <- response_log_lik(response, parameters)
  # only the ratios within a community matter; scaled, the likelihood neither overflows nor underflows
  scaled <- exp(sweep(log_lik, 2, apply(log_lik, 2, max)))
  efficiency <- loo::relative_eff(scaled, chain_id = chain_id, cores = cores)
  psis <- withCallingHandlers(
    loo::psis(-log_lik, r_eff = efficiency, cores = cores),
    warning = function(w) if (grepl("Pareto k", conditionMessage(w))) invokeRestart("muffleWarning"))
  log_weights <- weights(psis, log = TRUE, normalize = TRUE)
  ends <- loo::E_loo(drawn_rate(parameters), psis, type = "quantile", probs = interval_ends(interval))$value
  data.frame(score = column_log_sums(log_weights + rate_log_prob(rate, parameters)),
             elpd = column_log_sums(log_weights + log_lik),
             pareto_k = loo::pareto_k_values(psis),
             predicted = loo::E_loo(expected_rate(parameters), psis, type = "mean")$value,
             lower = ends[1, ], upper = ends[2, ],
             log_lik = colMeans(log_lik))
}

# Draws of a posterior that has not seen these communities -> scores; all draws count the same
left_out <- function(parameters, rate, response, interval) {
  log_mean <- function(x) column_log_sums(x) - log(nrow(x))
  ends <- apply(drawn_rate(parameters), 2, quantile, probs = interval_ends(interval), names = FALSE)
  data.frame(score = log_mean(rate_log_prob(rate, parameters)),
             elpd = log_mean(response_log_lik(response, parameters)),
             predicted = colMeans(expected_rate(parameters)),
             lower = ends[1, ], upper = ends[2, ])
}

# --- from fits to draws

# The parameters of the response for the communities `rows` of brms::prepare_predictions(), or for all
parameter_draws <- function(prepared, rows = NULL) {
  columns <- if (is.null(rows)) prepared$nobs else length(rows)
  sapply(names(prepared$dpars), function(name) {
    matrix(brms::get_dpar(prepared, name, i = rows), prepared$ndraws, columns)
  }, simplify = FALSE)
}

# The scores need the published rates and names, which are not in the fit but only in `spec`
check_same_data <- function(fit, spec) {
  used <- names(fit$data)
  same <- all(used %in% names(spec$data)) &&
    isTRUE(all.equal(as.list(fit$data), as.list(spec$data[used]), check.attributes = FALSE))
  if (!same) stop("the fit was made with other data than its settings give now")
}

# Leave-one-out scores of all communities by importance sampling, with all draws of the fit. To save memory
# they are calculated in blocks of `block` communities; 2 million numbers per matrix are 16 MB.
importance_scores <- function(fit, spec, evaluation, cores, block = max(1, floor(2e6 / brms::ndraws(fit)))) {
  prepared <- brms::prepare_predictions(fit)
  chains <- brms::nchains(fit)
  chain_id <- rep(seq_len(chains), each = prepared$ndraws / chains)
  rows <- seq_len(nrow(spec$data))
  # brms gives the effects of a Gaussian process only for all rows together
  whole <- spec$settings$location == "gaussian_process"
  blocks <- if (whole) list(rows) else split(rows, ceiling(rows / block))
  scores <- withr::with_seed(rstan::get_seed(fit$fit), lapply(blocks, function(these) {
    leave_one_out(parameter_draws(prepared, if (!whole) these), spec$data$published_rate[these],
                  spec$data$rate[these], chain_id, evaluation$interval, cores)
  }))
  do.call(rbind, unname(scores))
}

# The rows with a Pareto k above the limit, or without one: the weights cannot be trusted there
high_k <- function(scores, limit) which(is.na(scores$pareto_k) | scores$pareto_k > limit)

# Sample the model again without the communities `out`, with the settings `sampling`
sample_without <- function(fit, spec, out, sampling) {
  old <- options(warn = 1)   # as in fit_model(): the log has to show the warnings of Stan
  on.exit(options(old))
  # the Stan code, and so the priors, are those of the fit
  refit <- update(
    fit, newdata = spec$data[-out, ], recompile = FALSE, chains = sampling$chains, cores = sampling$chains,
    iter = sampling$iter, warmup = sampling$warmup, seed = sampling$seed, refresh = 0,
    control = list(adapt_delta = sampling$adapt_delta, max_treedepth = sampling$max_treedepth))
  stop_if_chains_missing(refit, sampling$chains)
  refit
}

# The scores of the communities `out` by a refit without them. A state without any other community gets its
# effects from the distribution of the states: the random numbers differ from refit to refit, but are the same
# if it is repeated.
score_left_out <- function(refit, spec, out, evaluation, seed) {
  withr::with_seed(seed + out[1], {
    prepared <- brms::prepare_predictions(refit, newdata = spec$data[out, ], allow_new_levels = TRUE,
                                          sample_new_levels = "gaussian")
    left_out(parameter_draws(prepared), spec$data$published_rate[out], spec$data$rate[out],
             evaluation$interval)
  })
}

# Refit without the communities `out`. Like a run of a plan, it gets one second attempt, with the settings
# second_... of section evaluation, if its Rhat is too high or a transition diverged. A small ESS is no
# reason: a score is one mean over thousands of draws. Returns `scores`, with the number of the `row`, and
# `record`, one row about the attempt that is used and why there was a second one.
refit_without <- function(fit, spec, out, evaluation, sampling) {
  started <- Sys.time()
  attempt <- function(settings) {
    refit <- sample_without(fit, spec, out, settings)
    check <- diagnose(refit, evaluation)
    list(refit = refit, check = check,
         converged = isTRUE(check$max_rhat <= evaluation$rhat_max) && check$divergent == 0)
  }
  used <- attempt(sampling)
  first <- list(max_rhat = NA, divergent = NA)
  if (!used$converged) {
    first <- used$check
    used <- NULL   # two of them at the same time need not fit into the memory
    second <- list(iter = evaluation$second_iter, warmup = evaluation$second_warmup,
                   adapt_delta = evaluation$second_adapt_delta)
    used <- attempt(utils::modifyList(unclass(sampling), second))
  }
  scores <- score_left_out(used$refit, spec, out, evaluation, sampling$seed)
  list(scores = data.frame(row = out, scores),
       record = data.frame(attempt = if (is.na(first$divergent)) 1 else 2,
                           max_rhat = used$check$max_rhat, min_bulk_ess = used$check$min_bulk_ess,
                           divergent = used$check$divergent,
                           first_max_rhat = first$max_rhat, first_divergent = first$divergent,
                           seconds = round(as.numeric(Sys.time() - started, units = "secs"), 1),
                           converged = used$converged))
}

# Calls make(), unless `file` holds its result for the same `key` already. The file appears under its name
# only when it is complete, so that a job that is killed leaves no half of one.
saved_or_made <- function(file, key, make) {
  if (file.exists(file)) {
    saved <- readRDS(file)
    if (identical(saved$key, key)) return(saved$result)
  }
  result <- make()
  unfinished <- paste0(file, ".part")
  saveRDS(list(key = key, result = result), unfinished)
  file.rename(unfinished, file)
  result
}

# One refit for each element of `groups`, the rows to leave out; as many at the same time as there are `cores`
# for all their chains. The names of `groups` say in the record who was left out. Every finished refit is
# saved in the folder `save_in`, and used if the evaluation is started again with the same settings. If a
# refit fails, the others are finished and saved before the error. Returns the `scores` of all refits and
# their `record`, a data frame with a row per refit.
refits_without <- function(fit, spec, groups, evaluation, sampling, cores, save_in) {
  dir.create(save_in, recursive = TRUE, showWarnings = FALSE)
  # what a result depends on, apart from the model: that is the same for all evaluations of a run folder
  relevant <- c("rhat_max", "interval", "second_iter", "second_warmup", "second_adapt_delta")
  settings <- c(unclass(sampling)[names(sampling)], unclass(evaluation)[relevant])
  # The compiled model in a fit.rds need not work on another computer. So it is compiled here, once for all.
  fit <- brms::recompile_model(fit, recompile = TRUE)
  refits <- parallel::mclapply(seq_along(groups), function(i) {
    out <- groups[[i]]
    # an error becomes its text
    refit <- tryCatch(
      saved_or_made(file.path(save_in, paste0("without_", out[1], ".rds")),
                    key = list(settings = settings, left_out = spec$data[out, ]),
                    make = function() refit_without(fit, spec, out, evaluation, sampling)),
      error = conditionMessage)
    message("refit ", i, " of ", length(groups), if (is.list(refit)) " finished" else " failed")
    refit
  }, mc.cores = max(1, floor(cores / sampling$chains)), mc.preschedule = FALSE)
  failed <- which(!vapply(refits, is.list, TRUE))
  if (length(failed) > 0) {
    # NULL comes back from a process that was killed
    reasons <- vapply(refits[failed], function(x) if (is.null(x)) "its process was killed" else x, "")
    stop(length(failed), " of ", length(groups), " refits failed; the others are saved and will be used by ",
         "the next evaluation. ", paste0("Without ", names(groups)[failed], ": ", reasons, collapse = "; "))
  }
  list(scores = do.call(rbind, lapply(refits, `[[`, "scores")),
       record = data.frame(left_out = names(groups), do.call(rbind, lapply(refits, `[[`, "record"))))
}

# The columns of a scored run in their order. What concerns the run as a whole are attributes.
score_table <- function(spec, scores, ...) {
  table <- data.frame(community = spec$data$community, rate = spec$data$published_rate, scores)
  if (!all(is.finite(table$score))) {
    stop("no finite score for ", paste(table$community[!is.finite(table$score)], collapse = ", "))
  }
  structure(table[SCORE_COLUMNS], ...)
}

#' Leave-one-out scores of a fit: a data frame with a row per community of `spec`, the model of the fit, and
#' the columns `community`, `rate` (as published), `score` (log probability of the interval of the rate),
#' `elpd` (log density, as in loo), `pareto_k`, `refitted`, `predicted` (mean of the rate), `lower` and
#' `upper` (prediction interval of probability `evaluation$interval`). Communities with a Pareto k above
#' `evaluation$pareto_k_max` are left out in a real refit, unless there are more than `evaluation$max_refits`
#' or `refit` is FALSE, as for the report's runs. A refit is sampled with `sampling`, whatever the fit had: it
#' only has to give one mean, and with the settings of a second attempt every one would take hours. Only if
#' its own Rhat or a divergent transition shows a problem, it is repeated once with the settings second_... of
#' `evaluation`. Finished refits are kept in the folder `save_in` for the case that the job breaks off. Two
#' attributes: `in_sample_log_lik`, the mean over the draws of the log-likelihood of all communities, and
#' `refits`, NULL without refits, else a data frame with a row per refit: `left_out` (the community),
#' `attempt` (1 or 2, the one that counts), its `max_rhat`, `min_bulk_ess` and number of `divergent`
#' transitions, `first_max_rhat` and `first_divergent` (of the first attempt if there was a second, else NA),
#' `seconds` (of both), and `converged`, whether the attempt that counts has a good Rhat and no divergence.
score_run <- function(fit, spec, evaluation, refit = TRUE, sampling = read_settings("sampling"),
                      cores = 1, save_in = tempfile("refits")) {
  check_same_data(fit, spec)
  scores <- importance_scores(fit, spec, evaluation, cores)
  scores$refitted <- FALSE
  high <- high_k(scores, evaluation$pareto_k_max)
  refits <- NULL
  if (refit && length(high) > 0 && length(high) <= evaluation$max_refits) {
    groups <- setNames(as.list(high), spec$data$community[high])
    refits <- refits_without(fit, spec, groups, evaluation, sampling, cores, save_in)
    scores[refits$scores$row, REFIT_COLUMNS] <- refits$scores[REFIT_COLUMNS]
    scores$refitted[high] <- TRUE
  }
  score_table(spec, scores, in_sample_log_lik = sum(scores$log_lik), refits = refits$record)
}

# A number from 1 to `folds` for each of `n` rows, by chance. It depends on nothing else, so that all runs of
# an experiment have the same folds.
fold_numbers <- function(n, folds, seed) withr::with_seed(seed, sample(rep_len(seq_len(folds), n)))

#' The scores of score_run() by cross-validation: the communities are divided by chance into `folds` parts,
#' and each part is predicted by a refit without it, sampled and repeated as in score_run(). `seed` is that of
#' the division. `pareto_k` is NA. In the attribute `refits`, `left_out` is the number of the fold.
kfold_run <- function(fit, spec, folds, seed, evaluation = read_settings("evaluation"),
                      sampling = read_settings("sampling"), cores = 1, save_in = tempfile("refits")) {
  check_same_data(fit, spec)
  rows <- seq_len(nrow(spec$data))
  groups <- split(rows, fold_numbers(length(rows), folds, seed))   # the names are the numbers of the folds
  refits <- refits_without(fit, spec, groups, evaluation, sampling, cores, save_in)
  scores <- data.frame(refits$scores[order(refits$scores$row), REFIT_COLUMNS], pareto_k = NA, refitted = TRUE)
  score_table(spec, scores, refits = refits$record)
}

# --- from scores to conclusions

# The standard error of the sum of values that belong to single communities
sum_se <- function(x) sqrt(length(x)) * sd(x)

# The numbers about a run that follow from the scores of its communities
summarise_scores <- function(scores) {
  residual <- scores$rate - scores$predicted
  # The rates are rounded, so the ends of the prediction intervals are, too: 1 is inside of [0.4, 0.996]. That
  # makes the intervals a little wider: a calibrated model has not 95 % of the rates inside, but 96 to 98 %.
  hundredths <- function(x) round(100 * x)
  inside <- hundredths(scores$rate) >= hundredths(scores$lower) &
    hundredths(scores$rate) <= hundredths(scores$upper)
  list(communities = nrow(scores),
       score = sum(scores$score),
       score_se = sum_se(scores$score),
       elpd = sum(scores$elpd),
       mean_absolute_error = mean(abs(residual)),
       share_inside = mean(inside),
       # the pattern that the report describes: low rates are predicted too high, high ones too low. A
       # positive value is no defect: the published rate is on both axes, so a perfect model has one, too. Its
       # size in data from the model itself is in evaluation/residual_slope.json, see describe_run().
       residual_slope = cov(residual, scores$rate) / var(scores$rate))
}

#' Is run `a` better than run `b`? Both are evaluated crime_runs of the same communities. Returns a list:
#' `difference`, the sum of score of `a` minus score of `b`; its standard error `se`; `low` and `high`, the
#' ends of its interval of probability `interval`; `factor`, the ratio of the probabilities that `a` and `b`
#' give to a community, as a geometric mean; `shown`: the interval does not contain 0, and the comparison is
#' not `marked`; `marked`: a run did not pass the convergence check, or one of the refits behind the scores
#' used here did not, not even in its second attempt, or there are more high Pareto k than `max_refits`, so
#' that no refit replaced them; `scores`: "kfold" if both runs have fold scores, else "importance_sampling";
#' `high_k_a` and `high_k_b`, the numbers of high Pareto k; `refits_not_converged_a` and
#' `refits_not_converged_b`, of the refits behind the scores used here. Stops if one of two corrected runs
#' needs fold scores and not both have them.
#'
#' The rule of the plans goes further: as soon as one corrected run of a plan needs folds, all of them get
#' folds. A comparison knows only its two runs, so the caller has to check this.
compare_runs <- function(a, b, interval) {
  for (run in list(a, b)) if (!is_evaluated(run)) stop(run$label, " is not evaluated")
  folds <- !is.null(a$metrics_kfold) && !is.null(b$metrics_kfold)
  corrected <- !isTRUE(a$info$report) && !isTRUE(b$info$report)
  if (corrected && !folds && (a$metrics$needs_kfold || b$metrics$needs_kfold)) {
    stop("a high Pareto k is too frequent for refits: ", a$label, " and ", b$label,
         " both need the scores of a cross-validation with folds")
  }
  if (folds && !identical(a$metrics_kfold[c("folds", "seed")], b$metrics_kfold[c("folds", "seed")])) {
    stop("the folds of ", a$label, " and ", b$label, " differ in number or seed")
  }
  read <- function(run) read.csv(if (folds) run$paths$pointwise_kfold else run$paths$pointwise)
  scores_a <- read(a)
  scores_b <- read(b)
  if (!identical(scores_a[c("community", "rate")], scores_b[c("community", "rate")])) {
    stop(a$label, " and ", b$label, " have other communities or rates, or another order of them")
  }
  differences <- scores_a$score - scores_b$score
  difference <- sum(differences)
  se <- sum_se(differences)
  ends <- difference + qnorm(interval_ends(interval)) * se
  bad_refits <- function(run) (if (folds) run$metrics_kfold else run$metrics)$refits_not_converged
  unreliable <- function(run) {
    !run$metrics$passed || bad_refits(run) > 0 || (!folds && run$metrics$high_k > run$metrics$max_refits)
  }
  marked <- unreliable(a) || unreliable(b)
  list(difference = difference, se = se, low = ends[1], high = ends[2],
       factor = exp(difference / length(differences)),
       shown = !marked && (ends[1] > 0 || ends[2] < 0), marked = marked,
       scores = if (folds) "kfold" else "importance_sampling",
       high_k_a = a$metrics$high_k, high_k_b = b$metrics$high_k,
       refits_not_converged_a = bad_refits(a), refits_not_converged_b = bad_refits(b))
}
