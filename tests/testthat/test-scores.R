# Tests of R/scores.R and of the evaluation of a run folder in R/experiments.R, with made-up draws. Expected
# values come from numerical integration, simulation, or models whose leave-one-out predictions are known
# exactly, not from the formulas of the package. test-scores-refit.R has the tests that need Stan.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-scores.R")'

evaluation <- read_settings("evaluation")
all_rates <- seq(0, 1, by = 0.01)

# one draw, the same for all rates
one_draw <- function(rate, mu, phi, ...) {
  drop(interval_log_prob(rate, matrix(mu, 1, length(rate)), matrix(phi, 1, length(rate)), ...))
}

# log of the integral of the beta density from `low` to `high`, scaled by its largest value there
integrated <- function(low, high, mu, phi) {
  density <- function(x) dbeta(x, mu * phi, (1 - mu) * phi, log = TRUE)
  top <- max(density(seq(low, high, length.out = 1001)[2:1000]))
  scaled <- integrate(function(x) exp(density(x) - top), low, high, rel.tol = 1e-11, subdivisions = 1000)
  log(scaled$value) + top
}

test_that("the probabilities of the 101 intervals add up to 1", {
  for (mu in c(0.003, 0.2, 0.5, 0.97)) {
    for (phi in c(0.3, 2, 18, 400)) {
      expect_equal(sum(exp(one_draw(all_rates, mu, phi))), 1, tolerance = 1e-10)
      expect_equal(sum(exp(one_draw(all_rates, mu, phi, zoi = 0.03, coi = 0.8))), 1, tolerance = 1e-10)
    }
  }
})

test_that("the uniform distribution gives the widths of the intervals", {
  p <- one_draw(all_rates, 0.5, 2)
  expect_equal(p[2:100], rep(log(0.01), 99), tolerance = 1e-12)
  expect_equal(p[c(1, 101)], rep(log(0.005), 2), tolerance = 1e-12)
})

test_that("the probabilities are those of numerical integration, on both sides of the distribution", {
  # rates far above and far below the mean, where one tail is 1 up to rounding
  cases <- expand.grid(rate = c(0.01, 0.12, 0.45, 0.5, 0.51, 0.55, 0.88, 0.99), mu = c(0.05, 0.4, 0.93),
                       phi = c(1.5, 18, 150))
  expected <- mapply(function(rate, mu, phi) integrated(rate - 0.005, rate + 0.005, mu, phi),
                     cases$rate, cases$mu, cases$phi)
  expect_lt(min(expected), -200)
  expect_equal(mapply(one_draw, cases$rate, cases$mu, cases$phi), expected, tolerance = 1e-9)
  for (mu in c(0.2, 0.6)) {
    expect_equal(one_draw(0, mu, 18), integrated(0, 0.005, mu, 18), tolerance = 1e-9)
    expect_equal(one_draw(1, mu, 18), integrated(0.995, 1, mu, 18), tolerance = 1e-9)
  }
})

test_that("a very improbable rate has a finite score", {
  # the example of the plan: the probability itself is smaller than any number that R can hold
  expected <- integrated(0.005, 0.015, 0.99, 200)
  expect_lt(expected, -745)
  expect_equal(one_draw(0.01, 0.99, 200), expected, tolerance = 1e-6)
  # the lower tail at 0.5 is 1 here, and also its logarithm is 0
  expect_equal(one_draw(0.5, 0.05, 2000), integrated(0.495, 0.505, 0.05, 2000), tolerance = 1e-9)
  # here even the logarithms of pbeta() break down
  p <- one_draw(all_rates, 0.0014, 15088)
  expect_true(all(is.finite(p)))
  expect_lt(p[12], -500)
  expect_true(all(is.finite(one_draw(all_rates, 0.9987, 18668))))
})

test_that("zero-one inflation has the probabilities of simulated rates", {
  n <- 4e5
  simulated <- withr::with_seed(1, {
    y <- rbeta(n, 0.1 * 6, 0.9 * 6)
    end <- runif(n) < 0.2
    y[end] <- as.numeric(runif(sum(end)) < 0.7)
    round(y, 2)
  })
  # zoi is the probability of 0 or 1, coi that of 1 given one of them
  p <- exp(one_draw(all_rates, 0.1, 6, zoi = 0.2, coi = 0.7))
  shares <- tabulate(round(100 * simulated) + 1, 101) / n
  expect_lt(max(abs(shares - p)), 0.003)
  expect_equal(p[101], 0.2 * 0.7 + 0.8 * pbeta(0.995, 0.6, 5.4, lower.tail = FALSE), tolerance = 1e-12)
})

test_that("draws are rows, communities are columns, and one phi per draw is enough", {
  mu <- matrix(c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6), 2)
  phi <- c(5, 50)
  p <- interval_log_prob(c(0, 0.29, 1), mu, phi, zoi = c(0.1, 0.2), coi = c(0.3, 0.4))
  expect_equal(dim(p), c(2, 3))
  rates <- c(0, 0.29, 1)
  for (s in 1:2) {
    for (i in 1:3) {
      expect_equal(p[s, i], one_draw(rates[i], mu[s, i], phi[s], zoi = c(0.1, 0.2)[s], coi = c(0.3, 0.4)[s]))
    }
  }
})

test_that("only rates as published have an interval, all of them", {
  expect_no_error(one_draw(load_data("us")$rate, 0.3, 10))
  # 0.29 * 100 is not 29 for a computer
  expect_equal(one_draw(0.29, 0.5, 2), log(0.01), tolerance = 1e-12)
  # a rate that was moved inside (0, 1) is not the published one
  expect_error(one_draw(1e-6, 0.3, 10), "published")
  expect_error(one_draw(1 - 1e-6, 0.3, 10), "published")
  expect_error(one_draw(1.01, 0.3, 10), "published")
})

# --- Leave-one-out: two models whose predictions without one community are known exactly

expect_near <- function(values, expected, distance) expect_lt(max(abs(values - expected)), distance)

# rates ~ beta(mu, phi = 6), mu uniform: the posterior on a fine grid of mu, with one row of `weights` per
# community, that of the posterior without it. `fitted` are the rates that the likelihood sees.
grid <- (seq_len(5000) - 0.5) / 5000
grid_log_lik <- function(fitted) sapply(fitted, function(y) dbeta(y, grid * 6, (1 - grid) * 6, log = TRUE))
normalised <- function(log_density) {
  density <- exp(log_density - max(log_density))
  density / sum(density)
}
below <- function(rate) pmin(rate + 0.005, 1)
above <- function(rate) pmax(rate - 0.005, 0)

beta_rates <- c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.05, 0.06, 0.07, 0.07, 0.08, 0.1, 0.1, 0.11, 0.12, 0.13,
                0.15, 0.16, 0.17, 0.2, 0.22, 0.25, 0.29, 0.35)

test_that("scores, ELPD and predictions of the beta model are those of the exact posterior without a rate", {
  fitted <- clamp_rate(beta_rates)
  log_lik <- grid_log_lik(fitted)
  mu <- withr::with_seed(3, sample(grid, 8000, TRUE, normalised(rowSums(log_lik))))
  parameters <- list(mu = matrix(mu, 8000, 24), phi = matrix(6, 8000, 24))
  loo <- withr::with_seed(4, leave_one_out(parameters, beta_rates, fitted, chain_id = rep(1:4, each = 2000),
                                           interval = 0.95))
  expect_lt(max(loo$pareto_k), 0.7)
  # a column per community: the posterior without it
  without <- sapply(1:24, function(i) normalised(rowSums(log_lik[, -i])))
  chance <- sapply(beta_rates, function(y) {
    pbeta(below(y), grid * 6, (1 - grid) * 6) - pbeta(above(y), grid * 6, (1 - grid) * 6)
  })
  expect_near(loo$score, log(colSums(without * chance)), 0.03)
  expect_near(loo$elpd, log(colSums(without * exp(log_lik))), 0.03)
  expect_near(loo$predicted, colSums(without * grid), 0.002)
  share_below <- function(ends) {
    sapply(1:24, function(i) sum(without[, i] * pbeta(ends[i], grid * 6, (1 - grid) * 6)))
  }
  expect_near(share_below(loo$lower), 0.025, 0.007)
  expect_near(share_below(loo$upper), 0.975, 0.007)
  # the mean over the draws of the log-likelihood, which the report calls in-sample ELPD
  all <- normalised(rowSums(log_lik))
  expect_near(loo$log_lik, colSums(all * log_lik), 0.03)
})

test_that("the weights remove the likelihood that the fit used", {
  # the first rate is 0 and the likelihood saw 1e-6; with the weights of a likelihood at 0.005 the score
  # is another one
  fitted <- clamp_rate(beta_rates)
  log_lik <- grid_log_lik(fitted)
  mu <- withr::with_seed(3, sample(grid, 8000, TRUE, normalised(rowSums(log_lik))))
  parameters <- list(mu = matrix(mu, 8000, 1), phi = matrix(6, 8000, 1))
  score <- function(response) {
    leave_one_out(parameters, 0, response, chain_id = rep(1:4, each = 2000), interval = 0.95)$score
  }
  expect_gt(abs(score(1e-6) - score(0.005)), 0.1)
})

test_that("scores of the zero-one-inflated model are those of the exact posterior without a rate", {
  # mu as above, seen by the rates inside (0, 1) only; uniform priors of zoi and coi have beta posteriors
  rates <- c(0, 0, 1, 1, 1, 0.03, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.22, 0.3, 0.4)
  inside <- which(rates > 0 & rates < 1)
  log_lik <- grid_log_lik(rates[inside])
  s <- 8000
  parameters <- withr::with_seed(5, list(mu = sample(grid, s, TRUE, normalised(rowSums(log_lik))),
                                         phi = rep(6, s), zoi = rbeta(s, 1 + 5, 1 + 10),
                                         coi = rbeta(s, 1 + 3, 1 + 2)))
  parameters <- lapply(parameters, matrix, nrow = s, ncol = 15)
  loo <- withr::with_seed(6, leave_one_out(parameters, rates, rates, chain_id = rep(1:4, each = 2000),
                                           interval = 0.95))
  expect_lt(max(loo$pareto_k), 0.7)
  exact <- sapply(seq_along(rates), function(i) {
    ends <- sum(rates[-i] %in% c(0, 1))
    zoi <- (1 + ends) / (2 + 14)
    coi <- (1 + sum(rates[-i] == 1)) / (2 + ends)
    without <- normalised(rowSums(log_lik[, inside != i]))
    chance <- sum(without * (pbeta(below(rates[i]), grid * 6, (1 - grid) * 6) -
                               pbeta(above(rates[i]), grid * 6, (1 - grid) * 6)))
    point <- if (rates[i] == 0) zoi * (1 - coi) else if (rates[i] == 1) zoi * coi else 0
    density <- if (point > 0) point else (1 - zoi) * sum(without * exp(log_lik[, which(inside == i)]))
    c(score = log((1 - zoi) * chance + point), elpd = log(density),
      predicted = zoi * coi + (1 - zoi) * sum(without * grid))
  })
  expect_near(loo$score, exact["score", ], 0.03)
  expect_near(loo$elpd, exact["elpd", ], 0.03)
  expect_near(loo$predicted, exact["predicted", ], 0.005)
})

# made-up draws of 6 communities, 4 chains of 250
made_up <- local({
  mu <- withr::with_seed(8, matrix(plogis(rnorm(6000, rep(c(-2, -1, 0, 0, 1, 2), each = 1000), 0.2)), 1000))
  list(mu = mu, phi = matrix(withr::with_seed(9, rgamma(1000, 100, 10)), 1000, 6))
})
made_up_rates <- c(0.1, 0.3, 0.4, 0.55, 0.8, 0.9)
chains <- rep(1:4, each = 250)

test_that("the ELPD is the one of loo", {
  loo <- leave_one_out(made_up, made_up_rates, made_up_rates, chains, interval = 0.95)
  log_lik <- sapply(1:6, function(i) {
    dbeta(made_up_rates[i], made_up$mu[, i] * made_up$phi[, i], (1 - made_up$mu[, i]) * made_up$phi[, i],
          log = TRUE)
  })
  reference <- loo::loo(log_lik, r_eff = loo::relative_eff(exp(log_lik), chains))
  expect_equal(loo$elpd, unname(reference$pointwise[, "elpd_loo"]))
  expect_equal(loo$pareto_k, unname(reference$diagnostics$pareto_k))
})

test_that("a community that no draw has seen gets the plain means over the draws", {
  out <- withr::with_seed(1, left_out(made_up, made_up_rates, made_up_rates, interval = 0.8))
  for (i in 1:6) {
    a <- made_up$mu[, i] * made_up$phi[, i]
    b <- made_up$phi[, i] - a
    chance <- pbeta(made_up_rates[i] + 0.005, a, b) - pbeta(made_up_rates[i] - 0.005, a, b)
    expect_equal(out$score[i], log(mean(chance)))
    expect_equal(out$elpd[i], log(mean(dbeta(made_up_rates[i], a, b))))
    expect_equal(mean(pbeta(out$lower[i], a, b)), 0.1, tolerance = 0.3)
    expect_equal(mean(pbeta(out$upper[i], a, b)), 0.9, tolerance = 0.05)
  }
  expect_equal(out$predicted, colMeans(made_up$mu))
})

# --- score_run(): which communities are left out in a refit

# replaces importance sampling and refits: 30 communities, of which `high` have a Pareto k that is too high
without_fits <- function(high, .env = parent.frame()) {
  asked <- new.env()
  importance_scores <- function(fit, spec, evaluation, cores) {
    k <- replace(rep(0.2, 30), high, 0.71)
    if (length(high) > 0) k[high[1]] <- Inf
    data.frame(score = -(1:30), elpd = 1:30, pareto_k = k, predicted = 0.5, lower = 0.1, upper = 0.9,
               log_lik = 2)
  }
  refits <- function(fit, spec, groups, evaluation, sampling, cores, save_in) {
    asked$groups <- groups
    asked$sampling <- sampling
    asked$save_in <- save_in
    scores <- data.frame(row = unlist(groups), score = -100, elpd = -200, predicted = 0.6, lower = 0.2,
                         upper = 0.8)
    list(scores = scores, record = data.frame(left_out = names(groups), attempt = 1))
  }
  testthat::local_mocked_bindings(importance_scores = importance_scores, refits_without = refits,
                                  check_same_data = function(fit, spec) NULL, .package = "crimebayes",
                                  .env = .env)
  asked
}
thirty <- list(data = data.frame(community = sprintf("town %d", 1:30), published_rate = (1:30) / 100))
SCORE_COLUMNS_EXPECTED <- c("community", "rate", "score", "elpd", "pareto_k", "refitted", "predicted",
                            "lower", "upper")

test_that("communities with a high Pareto k get the values of their refits", {
  asked <- without_fits(high = c(4, 17))
  scores <- score_run(NULL, thirty, evaluation, save_in = "folder")
  expect_named(scores, SCORE_COLUMNS_EXPECTED)
  expect_equal(asked$groups, list("town 4" = 4, "town 17" = 17))   # one refit for each
  expect_equal(asked$save_in, "folder")
  expect_equal(which(scores$refitted), c(4, 17))
  expect_equal(scores$score, replace(-(1:30), c(4, 17), -100))
  expect_equal(scores$elpd, replace(1:30, c(4, 17), -200))
  expect_equal(scores$predicted[c(3, 4)], c(0.5, 0.6))
  expect_equal(scores$lower[c(17, 18)], c(0.2, 0.1))
  # the k of the importance sampling stays, so that it can be counted
  expect_equal(scores$pareto_k[c(4, 17)], c(Inf, 0.71))
  expect_equal(scores$rate, thirty$data$published_rate)
  expect_equal(attr(scores, "refits")$left_out, c("town 4", "town 17"))
  expect_equal(attr(scores, "in_sample_log_lik"), 60)
  # the sampler settings of configs/, or those that are given
  expect_equal(asked$sampling, read_settings("sampling"))
  fewer <- read_settings("sampling", changes = list(iter = 3000))
  score_run(NULL, thirty, evaluation, sampling = fewer)
  expect_equal(asked$sampling, fewer)
  kfold_run(NULL, thirty, folds = 2, seed = 1, sampling = fewer)
  expect_equal(asked$sampling, fewer)
})

test_that("no refits without high k, with more than max_refits of them, and for the report's runs", {
  untouched <- function(high, ...) {
    asked <- without_fits(high)
    scores <- score_run(NULL, thirty, evaluation, ...)
    expect_null(asked$groups)
    expect_false(any(scores$refitted))
    expect_equal(scores$score, -(1:30))
    expect_null(attr(scores, "refits"))
  }
  untouched(integer())
  untouched(1:21)
  untouched(c(4, 17), refit = FALSE)
  asked <- without_fits(1:20)
  expect_equal(sum(score_run(NULL, thirty, evaluation)$refitted), 20)
})

test_that("folds depend on seed and number of rows only and are of equal size", {
  folds <- fold_numbers(1994, 10, seed = 42)
  expect_equal(sort(unique(folds)), 1:10)
  expect_lte(diff(range(table(folds))), 1)
  set.seed(1)
  before <- .Random.seed
  expect_identical(fold_numbers(1994, 10, seed = 42), folds)
  expect_identical(.Random.seed, before)
  expect_false(identical(fold_numbers(1994, 10, seed = 43), folds))
  expect_false(is.unsorted(rle(sort(folds))$values))
  expect_gt(length(rle(folds)$lengths), 1000)   # shuffled, not in blocks
})

test_that("cross-validation leaves every community out once and keeps the order of the rows", {
  asked <- without_fits(integer())
  scores <- kfold_run(NULL, thirty, folds = 7, seed = 42)
  expect_length(asked$groups, 7)
  expect_equal(asked$sampling, read_settings("sampling"))
  expect_equal(sort(unlist(asked$groups, use.names = FALSE)), 1:30)
  expect_named(asked$groups, as.character(1:7))
  expect_named(scores, SCORE_COLUMNS_EXPECTED)
  expect_equal(scores$community, thirty$data$community)
  expect_true(all(scores$refitted))
  expect_true(all(is.na(scores$pareto_k)))
  expect_equal(attr(scores, "refits")$left_out, as.character(1:7))
  # the results of the refits come in the order of the folds
  local_mocked_bindings(refits_without = function(fit, spec, groups, evaluation, sampling, cores, save_in) {
    row <- unlist(groups, use.names = FALSE)
    scores <- data.frame(row = row, score = -row, elpd = row, predicted = row / 100, lower = 0, upper = 1)
    list(scores = scores)
  }, .package = "crimebayes")
  scores <- kfold_run(NULL, thirty, folds = 7, seed = 42)
  expect_equal(scores$score, -(1:30))
  expect_equal(scores$predicted, scores$rate)
})

# --- refits: the second attempt, and the results that are kept until the evaluation is finished

fine <- list(max_rhat = 1.002, min_bulk_ess = 90, divergent = 0)   # a low ESS is no reason to repeat a refit
rhat <- replace(fine, "max_rhat", 1.011)
divergent <- replace(fine, "divergent", 1)

# refit_without() for rows 4 and 5, where the first and the second attempt have these diagnostics
attempts <- function(first, second = NULL) {
  used <- list()
  local_mocked_bindings(
    sample_without = function(fit, spec, out, sampling) {
      used <<- c(used, list(unlist(sampling[c("chains", "iter", "warmup", "adapt_delta", "seed")])))
      length(used)
    },
    diagnose = function(fit, evaluation) list(first, second)[[fit]],
    score_left_out = function(refit, spec, out, evaluation, seed) {
      data.frame(score = -refit, elpd = refit, predicted = 0.5, lower = 0, upper = 1)
    }, .package = "crimebayes")
  c(refit_without(NULL, NULL, 4:5, evaluation, read_settings("sampling")), list(used = used))
}

test_that("a refit that fails gets one second attempt, and its scores count", {
  result <- attempts(fine)
  expect_length(result$used, 1)
  expect_equal(result$used[[1]], c(chains = 4, iter = 4000, warmup = 2000, adapt_delta = 0.95, seed = 42))
  expect_equal(result$scores$row, 4:5)
  expect_equal(result$scores$score, c(-1, -1))
  expect_named(result$record, c("attempt", "max_rhat", "min_bulk_ess", "divergent", "first_max_rhat",
                                "first_divergent", "seconds", "converged"))
  expect_equal(result$record[1:4],
               data.frame(attempt = 1, max_rhat = 1.002, min_bulk_ess = 90, divergent = 0))
  expect_true(is.na(result$record$first_max_rhat) && is.na(result$record$first_divergent))
  expect_true(result$record$converged)
  for (first in list(rhat, divergent, replace(fine, "max_rhat", NA))) {
    result <- attempts(first, fine)
    expect_equal(result$used[[2]], c(chains = 4, iter = 8000, warmup = 4000, adapt_delta = 0.99, seed = 42))
    expect_equal(result$scores$score, c(-2, -2))
    expect_equal(result$record$attempt, 2)
    expect_equal(result$record$max_rhat, 1.002)
    expect_equal(result$record$first_max_rhat, first$max_rhat)
    expect_equal(result$record$first_divergent, first$divergent)
    expect_true(result$record$converged)
  }
  # no third one
  result <- attempts(divergent, rhat)
  expect_length(result$used, 2)
  expect_false(result$record$converged)
})

# replaces compiling and sampling; `work(out)` is called for every refit that is really made
with_refits <- function(work, .env = parent.frame()) {
  testthat::local_mocked_bindings(recompile_model = function(x, recompile) {
    if (!recompile) stop("the compiled code of a saved fit is not to be used")
    x
  }, .package = "brms", .env = .env)
  testthat::local_mocked_bindings(refit_without = function(fit, spec, out, evaluation, sampling) {
    work(out)
    list(scores = data.frame(row = out, score = -out - sampling$iter), record = data.frame(attempt = out[1]))
  }, .package = "crimebayes", .env = .env)
}
three <- list("town 4" = 4, "town 17" = 17, "town 20" = 20)
sampling <- read_settings("sampling")

test_that("a refit that breaks off stops the evaluation after the others, which are not repeated", {
  made <- c()
  broken <- 17
  with_refits(function(out) {
    if (out[1] %in% broken) stop("no more memory")
    made <<- c(made, out)
  })
  folder <- file.path(withr::local_tempdir(), "refits")
  run <- function(sampling, groups = three, evaluation = read_settings("evaluation")) {
    made <<- c()
    suppressMessages(refits_without(NULL, thirty, groups, evaluation, sampling, cores = 1, save_in = folder))
  }
  expect_error(run(sampling), "1 of 3 refits.*town 17: no more memory")
  expect_equal(made, c(4, 20))
  broken <- NULL
  result <- run(sampling)
  expect_equal(made, 17)
  expect_equal(result$scores$row, c(4, 17, 20))
  expect_equal(result$scores$score, -c(4, 17, 20) - 4000)
  expect_equal(result$record, data.frame(left_out = names(three), attempt = c(4, 17, 20)))
  expect_equal(run(sampling), result)
  expect_null(made)
  # saved results of other settings are not used
  run(read_settings("sampling", changes = list(iter = 5000)))
  expect_equal(made, c(4, 17, 20))
  run(sampling)
  expect_equal(made, c(4, 17, 20))
  run(sampling, evaluation = read_settings("evaluation", changes = list(second_iter = 9000)))
  expect_equal(made, c(4, 17, 20))
  # nor those of a fold that begins with the same community
  run(sampling)
  run(sampling, groups = list("1" = c(4, 9), "2" = 17))
  expect_equal(made, c(4, 9))
})

test_that("a refit whose process is killed does not take the others with it", {
  with_refits(function(out) if (out == 17) tools::pskill(Sys.getpid(), tools::SIGKILL))
  folder <- file.path(withr::local_tempdir(), "refits")
  expect_error(suppressWarnings(suppressMessages(
    refits_without(NULL, thirty, three, evaluation, sampling, cores = 8, save_in = folder))),
    "1 of 3 refits.*town 17: its process was killed")
  expect_length(list.files(folder), 2)
})

# --- the path from a fit to its scores, with made-up draws in place of brms::prepare_predictions()

test_that("scores do not depend on the size of the blocks", {
  prepared <- structure(list(ndraws = 1000, nobs = 6, dpars = list(mu = made_up$mu, phi = made_up$phi[, 1])),
                        class = "brmsprep")
  local_mocked_bindings(prepare_predictions = function(...) prepared, nchains = function(...) 4,
                        ndraws = function(...) 1000, .package = "brms")
  local_mocked_bindings(get_seed = function(...) 42, .package = "rstan")
  spec <- list(settings = list(location = "none"),
               data = data.frame(published_rate = made_up_rates, rate = made_up_rates))
  whole <- importance_scores(NULL, spec, evaluation, cores = 1)
  expect_equal(nrow(whole), 6)
  expect_equal(whole$elpd, leave_one_out(made_up, made_up_rates, made_up_rates, chains, 0.95)$elpd)
  for (block in c(1, 2, 4)) {
    expect_equal(importance_scores(NULL, spec, evaluation, cores = 1, block = block), whole, info = block)
  }
})

test_that("a fit of other data than the settings give is not scored", {
  spec <- list(data = data.frame(community = c("a", "b", "c"), published_rate = c(0, 0.5, 1),
                                 rate = c(1e-6, 0.5, 1 - 1e-6), PctIlleg = c(0.1, 0.2, 0.3)))
  fit <- list(data = spec$data[c("rate", "PctIlleg")])
  expect_no_error(check_same_data(fit, spec))
  expect_error(check_same_data(list(data = fit$data[c(2, 1, 3), ]), spec), "other data")
  expect_error(check_same_data(list(data = fit$data[1:2, ]), spec), "other data")
})

test_that("spline columns come from the basis in the fit, not from a new calculation", {
  # The eigenvectors behind them depend on the linear algebra library, so that another computer would find
  # other columns for the same draws. Here the fit has one eigenvector with the other sign.
  spec <- model_spec(read_settings("model", changes = list(data = "california", location = "splines")))
  arguments <- list(spec$formula, data = spec$data, family = spec$family, prior = spec$priors)
  sampled <- do.call(brms::standata, arguments)$Zs_1_1
  fit <- do.call(brms::brm, c(arguments, empty = TRUE))
  columns <- function(fit) brms::standata(fit)$Zs_1_1
  expect_equal(columns(fit), sampled, tolerance = 1e-12, ignore_attr = TRUE)
  vectors <- fit$basis$dpars$mu$sm[[1]]$re[[1]]$trans.U
  fit$basis$dpars$mu$sm[[1]]$re[[1]]$trans.U <- vectors %*% diag(c(-1, rep(1, ncol(vectors) - 1)))
  turned <- colSums(columns(fit) * sampled) < 0
  expect_equal(sum(turned), 1)
  expect_equal(abs(columns(fit)), abs(sampled), tolerance = 1e-12, ignore_attr = TRUE)
})

# --- run folders

# Five communities: residuals 0, 0.1, -0.1, 0.2, 0.3 for rates 0, 0.2, 0.4, 0.6, 1
five_scores <- function(score = c(-4, -5, -3, -6, -2), pareto_k = rep(0.1, 5), refits = NULL) {
  scores <- data.frame(community = c("Aa city", "Bb town", "Cc, city", "Dd city", "Ee city"),
                       rate = c(0, 0.2, 0.4, 0.6, 1), score = score, elpd = c(1, 2, 3, 4, 5.5),
                       pareto_k = pareto_k, refitted = FALSE, predicted = c(0, 0.1, 0.5, 0.4, 0.7),
                       lower = c(0.004, 0.21, 0.1, 0.1, 0.4), upper = c(0.3, 0.5, 0.396, 0.8, 0.996))
  structure(scores, in_sample_log_lik = 17.25, refits = refits)
}
# the record of refits with these attempts
refit_record <- function(left_out, attempt, converged = TRUE) {
  data.frame(left_out = left_out, attempt = attempt, max_rhat = 1.002, min_bulk_ess = 900.5, divergent = 0,
             first_max_rhat = ifelse(attempt == 2, 1.034, NA), first_divergent = ifelse(attempt == 2, 3, NA),
             seconds = 12.5, converged = converged)
}

test_that("the metrics are those of a calculation by hand", {
  metrics <- summarise_scores(five_scores())
  expect_equal(metrics$communities, 5)
  expect_equal(metrics$score, -20)
  expect_equal(metrics$score_se, sqrt(5 * 2.5))   # the variance of the five scores is 2.5
  expect_equal(metrics$elpd, 15.5)
  expect_equal(metrics$mean_absolute_error, 0.14)
  # rates are published with two digits: 0 is inside of [0.004, 0.3], 1 inside of [0.4, 0.996] and 0.4 inside
  # of [0.1, 0.396], but 0.2 is outside of [0.21, 0.5]
  expect_equal(metrics$share_inside, 0.8)
  # covariance of rate and residual over the variance of the rate: mean rate 0.44, mean residual 0.1
  expect_equal(metrics$residual_slope, 0.18 / 0.592, tolerance = 1e-9)
})

# a fitted run folder with made-up records and without fit.rds
fitted_folder <- function(label = "r01_pooled", report = FALSE, passed = TRUE,
                          sampling = list(), out = withr::local_tempdir(.local_envir = parent.frame())) {
  run <- open_run(file.path(out, label))
  dir.create(run$folder, recursive = TRUE)
  write_settings(read_settings("model"), run$paths$model)
  write_settings(read_settings("sampling", changes = sampling), run$paths$sampling)
  write_record(list(passed = passed), run$paths$diagnostics)
  write_record(list(report = report), run$paths$info)
  open_run(run$folder)
}

# replaces everything of an evaluation that needs a fit
without_scoring <- function(..., .env = parent.frame()) {
  steps <- list(load_fit = function(run) "fit", model_spec = function(settings) "spec",
                git_describe = function(...) "1ebd188",
                score_run = function(...) five_scores(), kfold_run = function(...) five_scores())
  steps[...names()] <- list(...)
  do.call(testthat::local_mocked_bindings, c(steps, .package = "crimebayes", .env = .env))
}

test_that("an evaluated run has its scores and metrics, read back with the same values", {
  values <- five_scores(score = -c(1 / 3, pi, sqrt(2), 1e-9, 12345.678901234567),
                        pareto_k = c(0.1, 0.8, 0.3, Inf, 0.2),
                        refits = refit_record(c("Bb town", "Cc, city"), attempt = c(1, 2), c(TRUE, FALSE)))
  values$refitted <- values$pareto_k > 0.7
  asked <- NULL
  without_scoring(score_run = function(fit, spec, evaluation, refit, sampling, cores, save_in) {
    asked <<- list(refit = refit, sampling = sampling, cores = cores)
    dir.create(save_in)
    folder <<- save_in
    values
  })
  folder <- NULL
  # a second attempt: its refits have the sampler of the first one nevertheless
  run <- fitted_folder(sampling = list(iter = 8000, warmup = 4000, adapt_delta = 0.99))
  run <- evaluate_run(run, cores = 3)
  expect_true(is_evaluated(run))
  expect_equal(run$sampling$iter, 8000)
  expect_equal(asked, list(refit = TRUE, sampling = read_settings("sampling"), cores = 3))
  written <- read.csv(run$paths$pointwise)
  expect_named(written, SCORE_COLUMNS_EXPECTED)
  for (column in names(written)) expect_identical(written[[column]], values[[column]], info = column)
  metrics <- run$metrics
  expect_equal(metrics$score, sum(values$score), tolerance = 1e-14)
  expect_equal(metrics$in_sample_log_lik, 17.25)
  expect_equal(metrics$high_k, 2)
  expect_equal(metrics[c("refits", "refits_second_attempt", "refits_not_converged", "refits_iter",
                         "refits_adapt_delta")],
               list(refits = 2, refits_second_attempt = 1, refits_not_converged = 1, refits_iter = 4000,
                    refits_adapt_delta = 0.95))
  # one line for each refit; the saved results of the refits are no longer needed
  expect_equal(basename(run$paths$refits), "refits.csv")
  expect_equal(read.csv(run$paths$refits), attr(values, "refits"))
  expect_equal(folder, file.path(run$folder, "refits"))
  expect_false(dir.exists(folder))
  expect_false(metrics$needs_kfold)
  expect_true(metrics$passed)
  expect_equal(metrics[c("pareto_k_max", "max_refits", "interval")],
               list(pareto_k_max = 0.7, max_refits = 20, interval = 0.95))
  expect_equal(metrics$commit, "1ebd188")
})

test_that("the report's runs are scored without refits and never ask for folds", {
  many <- evaluation$max_refits + 1
  scores <- data.frame(community = "a", rate = 0.5, score = -1 - (1:30) / 10, elpd = 1, pareto_k = 0.2,
                       refitted = FALSE, predicted = 0.4, lower = 0, upper = 1)
  scores$rate[1:3] <- c(0, 0.2, 1)
  scores$pareto_k[seq_len(many)] <- 0.9
  scores <- structure(scores, in_sample_log_lik = 1)
  asked <- NULL
  without_scoring(score_run = function(fit, spec, evaluation, refit, sampling, cores, save_in) {
    asked <<- refit
    scores
  })
  report <- evaluate_run(fitted_folder("r08_report_pooled", report = TRUE, passed = FALSE))
  expect_false(asked)
  expect_equal(report$metrics$high_k, many)
  expect_false(report$metrics$needs_kfold)
  expect_identical(report$metrics$refits_iter, NA)   # there were no refits
  expect_equal(report$metrics$refits_second_attempt, 0)
  expect_false(file.exists(report$paths$refits))
  expect_false(report$metrics$passed)
  corrected <- evaluate_run(fitted_folder())
  expect_true(asked)
  expect_true(corrected$metrics$needs_kfold)
})

test_that("an evaluation that breaks off leaves the run unevaluated", {
  without_scoring()
  run <- evaluate_run(fitted_folder())
  # the record of an evaluation with refits does not outlive one without
  writeLines("left_out", run$paths$refits)
  expect_false(file.exists(evaluate_run(run)$paths$refits))
  # a second evaluation, which breaks off at the first or at the second of its two files
  for (step in c("write_table", "write_record")) {
    run <- evaluate_run(run)
    expect_true(is_evaluated(run))
    local({
      do.call(without_scoring, setNames(list(function(...) stop("disk full")), step))
      dir.create(run$paths$saved_refits)
      expect_error(evaluate_run(run), "disk full")
      expect_true(dir.exists(run$paths$saved_refits))   # for the next try
    })
    expect_false(is_evaluated(run), info = step)
  }
  expect_error(evaluate_run(open_run(file.path(withr::local_tempdir(), "r01_pooled"))), "not fitted")
})

test_that("fold scores stand next to the others, with the folds and the seed", {
  asked <- NULL
  without_scoring(kfold_run = function(fit, spec, folds, seed, evaluation, sampling, cores, save_in) {
    asked <<- list(folds = folds, seed = seed, iter = sampling$iter, cores = cores,
                   save_in = basename(save_in))
    dir.create(save_in)
    transform(five_scores(score = 1:5), pareto_k = NA, refitted = TRUE) |>
      structure(refits = refit_record(1:3, attempt = c(2, 2, 1), c(TRUE, FALSE, TRUE)))
  })
  run <- evaluate_run(fitted_folder())
  expect_null(run$metrics_kfold)
  run <- evaluate_kfold(run, cores = 8)
  expect_equal(asked, list(folds = 10, seed = 42, iter = 4000, cores = 8, save_in = "refits_kfold"))
  expect_equal(run$metrics$score, -20)
  expect_equal(run$metrics_kfold$score, 15)
  expect_equal(run$metrics_kfold[c("folds", "seed", "refits_second_attempt", "refits_not_converged",
                                   "refits_iter")],
               list(folds = 10, seed = 42, refits_second_attempt = 2, refits_not_converged = 1,
                    refits_iter = 4000))
  # the check of the fit to all communities says nothing about the folds
  expect_null(run$metrics_kfold$passed)
  expect_true(run$metrics_kfold$fit_passed)
  expect_equal(read.csv(run$paths$refits_kfold)$left_out, 1:3)
  expect_false(dir.exists(run$paths$saved_folds))
  expect_equal(read.csv(run$paths$pointwise_kfold)$score, 1:5)
  expect_equal(basename(run$paths$pointwise_kfold), "pointwise_kfold.csv")
})

# --- comparisons

# an evaluated run folder; `change` edits the metrics, `folds` are its scores of a cross-validation
evaluated <- function(score, report = FALSE, passed = TRUE, change = list(), folds = NULL,
                      scores = five_scores(score, refits = refits), refits = NULL, fold_refits = NULL,
                      seed = 42, .env = parent.frame()) {
  without_scoring(score_run = function(...) scores,
                  kfold_run = function(...) five_scores(folds, refits = fold_refits))
  out <- withr::local_tempdir(.local_envir = .env)
  run <- evaluate_run(fitted_folder(report = report, passed = passed, out = out))
  write_record(modifyList(run$metrics, change), run$paths$metrics)
  if (!is.null(folds)) {
    run <- evaluate_kfold(run)
    write_record(modifyList(run$metrics_kfold, list(seed = seed)), run$paths$metrics_kfold)
  }
  open_run(run$folder)
}
low_scores <- c(-4, -5, -3, -6, -2)
better_by <- c(1, 2, 3, 2, 2)   # sum 10, variance 0.5

test_that("a difference has the standard error, interval and factor of a calculation by hand", {
  a <- evaluated(low_scores + better_by)
  b <- evaluated(low_scores)
  result <- compare_runs(a, b, interval = 0.95)
  expect_equal(result$difference, 10)
  expect_equal(result$se, sqrt(5 * 0.5))
  expect_equal(c(result$low, result$high), 10 + c(-1, 1) * 1.959964 * sqrt(2.5), tolerance = 1e-6)
  expect_equal(result$factor, exp(2))
  expect_true(result$shown)
  expect_false(result$marked)
  expect_equal(result$scores, "importance_sampling")
  # the other way round it is shown, too: that `a` is worse
  reverse <- compare_runs(b, a, interval = 0.95)
  expect_equal(reverse$difference, -10)
  expect_true(reverse$shown)
  # a wider interval can contain 0: the half width is 3.29 SE for 0.999, and 10 / sqrt(2.5) = 6.3
  expect_equal(compare_runs(a, b, 0.975)$high, 10 + 2.241403 * sqrt(2.5), tolerance = 1e-6)
  noisy <- evaluated(low_scores + c(9, -6, 8, -5, 4))
  expect_false(compare_runs(noisy, b, 0.95)$shown)
})

test_that("a run that did not pass marks the comparison, and nothing is shown", {
  good <- evaluated(low_scores)
  failed <- evaluated(low_scores + better_by, passed = FALSE)
  for (result in list(compare_runs(failed, good, 0.95), compare_runs(good, failed, 0.95))) {
    expect_true(result$marked)
    expect_false(result$shown)
    expect_equal(abs(result$difference), 10)
  }
})

test_that("a report's run with more than 20 high k marks the comparison, with 20 it does not", {
  baseline <- evaluated(low_scores, report = TRUE)
  with_high_k <- function(n, .env = parent.frame()) {
    evaluated(low_scores + better_by, report = TRUE, change = list(high_k = n), .env = .env)
  }
  result <- compare_runs(with_high_k(21), baseline, 0.95)
  expect_true(result$marked)
  expect_false(result$shown)
  expect_equal(c(result$high_k_a, result$high_k_b), c(21, 0))
  result <- compare_runs(with_high_k(20), baseline, 0.95)
  expect_false(result$marked)
  expect_true(result$shown)
})

test_that("refits that failed twice mark a comparison if its scores come from them", {
  failed <- refit_record("Bb town", attempt = 2, converged = FALSE)
  good <- evaluated(low_scores, folds = low_scores)
  bad <- evaluated(low_scores + better_by, refits = failed)
  for (result in list(compare_runs(bad, good, 0.95), compare_runs(good, bad, 0.95))) {
    expect_true(result$marked)
    expect_false(result$shown)
  }
  result <- compare_runs(bad, good, 0.95)
  expect_equal(c(result$refits_not_converged_a, result$refits_not_converged_b), c(1, 0))
  # with fold scores the refits of single communities do not matter, only those of the folds
  bad <- evaluated(low_scores + better_by, refits = failed, folds = low_scores + better_by)
  result <- compare_runs(bad, good, 0.95)
  expect_equal(result$scores, "kfold")
  expect_false(result$marked)
  expect_true(result$shown)
  expect_equal(result$refits_not_converged_a, 0)
  bad <- evaluated(low_scores + better_by, folds = low_scores + better_by,
                   fold_refits = transform(failed, left_out = 1))
  result <- compare_runs(good, bad, 0.95)
  expect_true(result$marked)
  expect_false(result$shown)
  expect_equal(c(result$refits_not_converged_a, result$refits_not_converged_b), c(0, 1))
  # a second attempt that worked is as good as a first one
  repaired <- evaluated(low_scores + better_by, refits = transform(failed, converged = TRUE))
  expect_true(compare_runs(repaired, good, 0.95)$shown)
})

test_that("a corrected run that needs folds is compared only with fold scores for both", {
  many <- list(high_k = 25, needs_kfold = TRUE)
  a <- evaluated(low_scores + better_by, change = many)
  b <- evaluated(low_scores)
  expect_error(compare_runs(a, b, 0.95), "fold")
  expect_error(compare_runs(b, a, 0.95), "fold")
  a_folds <- evaluated(low_scores + better_by, change = many, folds = low_scores + 2 * better_by)
  expect_error(compare_runs(a_folds, b, 0.95), "fold")
  b_folds <- evaluated(low_scores, folds = low_scores)
  result <- compare_runs(a_folds, b_folds, 0.95)
  expect_equal(result$scores, "kfold")
  expect_equal(result$difference, 20)
  expect_false(result$marked)
  # against one of the report's runs there are no folds: the scores of importance sampling, but marked
  report <- evaluated(low_scores, report = TRUE)
  result <- compare_runs(a_folds, report, 0.95)
  expect_equal(result$scores, "importance_sampling")
  expect_equal(result$difference, 10)
  expect_true(result$marked)
  # other folds are another test
  other_folds <- evaluated(low_scores, folds = low_scores, seed = 43)
  expect_error(compare_runs(a_folds, other_folds, 0.95), "seed")
})

test_that("only the same communities in the same order are compared", {
  a <- evaluated(low_scores)
  swapped <- five_scores()[c(2, 1, 3, 4, 5), ]
  attr(swapped, "in_sample_log_lik") <- 1
  expect_error(compare_runs(a, evaluated(scores = swapped), 0.95), "communities")
  other_rate <- five_scores()
  other_rate$rate[2] <- 0.21
  expect_error(compare_runs(a, evaluated(scores = other_rate), 0.95), "communities")
  without_scoring()
  expect_error(compare_runs(a, fitted_folder("r06_hierarchical"), 0.95), "r06_hierarchical is not evaluated")
})
