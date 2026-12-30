# Slow tests of R/scores.R: small models that are compiled and sampled with Stan, their refits, and the
# agreement of the draws with brms.
#   CRIMEBAYES_SLOW=true Rscript -e 'pkgload::load_all(quiet = TRUE);
#     testthat::test_file("tests/testthat/test-scores-refit.R")'

# The Rhat of so short chains is often above 1.01. A refit that fails even here gets a short second attempt.
evaluation <- read_settings("evaluation", changes = list(rhat_max = 1.05, second_iter = 2000,
                                                         second_warmup = 1000))

# so few draws make Stan warn about the ESS, in the refits, too
quick <- read_settings("sampling", changes = list(iter = 1000, warmup = 500))
quick_fit <- function(spec, sampling = quick) suppressWarnings(fit_model(spec, sampling))
# for refits of a model that this process has compiled
without_compiling <- function(.env = parent.frame()) {
  testthat::local_mocked_bindings(recompile_model = function(x, recompile) x, .package = "brms", .env = .env)
}

small_spec <- function(rows, changes = list()) {
  spec <- model_spec(read_settings("model", changes = changes))
  spec$data <- spec$data[rows, ]
  spec
}

# the log-likelihood from our matrices, and the one of brms
expect_same_log_lik <- function(fit, spec) {
  ours <- response_log_lik(spec$data$rate, parameter_draws(brms::prepare_predictions(fit)))
  expect_equal(ours, unname(brms::log_lik(fit)), tolerance = 1e-10, ignore_attr = TRUE)
}

test_that("the scores of 60 communities agree with 60 real refits", {
  skip_if_not_slow()
  # with a rate of 0 and one of 1, which the model has seen as 1e-6 and 1 - 1e-6
  us <- load_data("us")
  inside <- setdiff(seq(1, 420, by = 7), which(us$rate %in% 0:1))
  spec <- small_spec(c(which(us$rate == 0)[1], which(us$rate == 1)[1], inside)[1:60])
  # 2 chains, so that 4 cores do two refits at the same time
  two_chains <- read_settings("sampling", changes = list(chains = 2, iter = 1000, warmup = 500))
  fit <- quick_fit(spec, two_chains)
  expect_same_log_lik(fit, spec)
  # as in a fit.rds from another computer, where the compiled code is of no use
  elsewhere <- fit
  elsewhere$fit@stanmodel <- new("stanmodel")
  scores <- suppressWarnings(score_run(elsewhere, spec, evaluation, sampling = two_chains, cores = 4))
  weighted <- score_run(fit, spec, evaluation, refit = FALSE)
  without_compiling()
  groups <- setNames(as.list(1:60), spec$data$community)
  refits <- suppressWarnings(refits_without(fit, spec, groups, evaluation, two_chains, cores = 4,
                                            save_in = withr::local_tempdir()))
  cat("\nSecond attempts:", sum(refits$record$attempt == 2), "of 60\n")
  expect_equal(refits$record$left_out, spec$data$community)
  refits <- refits$scores
  expect_equal(refits$row, 1:60)
  high <- weighted$pareto_k > 0.7
  by_k <- function(scores) tapply(scores$score - refits$score, ifelse(high, "k > 0.7", "k <= 0.7"), sum)
  cat("\nScores minus those of the refits, with weights only:\n")
  print(by_k(weighted))
  cat("with refits for k > 0.7:", sum(scores$score - refits$score), "of", sum(refits$score), "\n")

  expect_lt(abs(sum(scores$score) - sum(refits$score)), 1)
  expect_lt(abs(sum(scores$elpd) - sum(refits$elpd)), 1)
  expect_lt(max(abs(scores$score - refits$score)), 0.3)
  expect_lt(max(abs(scores$predicted - refits$predicted)), 0.03)
  # the end of a single interval comes from the 25 largest of 1000 draws
  expect_lt(abs(mean(scores$upper - refits$upper)), 0.02)
  # the rate of 1 is the case for which the refits exist: its weights fail, by more than all others together
  expect_true(high[2])
  expect_equal(scores$refitted, high)
  expect_equal(attr(scores, "refits")$left_out, spec$data$community[high])
  expect_gt(abs(weighted$score[2] - refits$score[2]), 1)
})

# One refit in this process, without compiling again: its scores, the refitted model itself, and the settings
# of its sampler. The first `failures` attempts are taken for failed.
refit_and_keep <- function(fit, spec, out, evaluation, sampling = quick, failures = 0) {
  kept <- NULL
  samplers <- list()
  local_mocked_bindings(diagnose = function(fit, evaluation) {
    kept <<- fit
    used <- fit$fit@stan_args[[4]]
    samplers <<- c(samplers, list(c(
      chain = used$chain_id, iter = used$iter, warmup = used$warmup, adapt_delta = used$control$adapt_delta,
      max_treedepth = used$control$max_treedepth, seed = as.numeric(used$seed))))
    list(max_rhat = if (length(samplers) > failures) 1 else 2, min_bulk_ess = 500, divergent = 0)
  }, .package = "crimebayes")
  scores <- suppressWarnings(refit_without(fit, spec, out, evaluation, sampling))$scores
  list(scores = scores, fit = kept, draws = posterior::as_draws_matrix(kept), samplers = samplers)
}

# Score and mean of the rate if the logit of the mean is normal in every draw, with these means and SDs: the
# average over 200 quantiles of the normal distribution, where brms draws one value
expected_scores <- function(rate, logit_mean, logit_sd, phi) {
  z <- qnorm((1:200 - 0.5) / 200)
  mu <- plogis(logit_mean + outer(logit_sd, z))
  chance <- pbeta(rate + 0.005, mu * phi, (1 - mu) * phi) - pbeta(rate - 0.005, mu * phi, (1 - mu) * phi)
  c(score = log(mean(chance)), predicted = mean(mu))
}

predictors <- predictor_set(load_data("us"), "five")

test_that("the only community of a state gets its effects from the distribution of the states", {
  skip_if_not_slow()
  us <- load_data("us")
  single <- which(us$state == 6 & us$rate == 0.3)[1]
  rows <- c(unlist(lapply(c(9, 25, 34, 48), function(state) which(us$state == state)[1:30])), single)
  spec <- small_spec(rows, list(state_effects = TRUE))
  fit <- quick_fit(spec)
  expect_same_log_lik(fit, spec)
  expect_equal(importance_scores(fit, spec, evaluation, cores = 1, block = 50),
               importance_scores(fit, spec, evaluation, cores = 1, block = 121))
  # another sampler than that of the fit, and once more another one for the second attempt, which counts
  other <- read_settings("sampling", changes = list(iter = 1400, warmup = 600, adapt_delta = 0.9, seed = 5))
  refit <- refit_and_keep(fit, spec, out = 121, evaluation, other, failures = 1)
  expect_equal(refit$samplers, list(
    c(chain = 4, iter = 1400, warmup = 600, adapt_delta = 0.9, max_treedepth = 10, seed = 5),
    c(chain = 4, iter = 2000, warmup = 1000, adapt_delta = 0.99, max_treedepth = 10, seed = 5)))
  expect_equal(nrow(refit$draws), 4000)
  expect_equal(nrow(refit$fit$data), 120)
  expect_false(6 %in% refit$fit$data$state)
  # the effects of a new state are normal with the SDs and correlations of the states
  x <- c(1, unlist(spec$data[121, predictors]))
  terms <- c("Intercept", predictors)
  sds <- refit$draws[, paste0("sd_state__", terms)]
  sd_of_state <- vapply(seq_len(nrow(refit$draws)), function(s) {
    correlation <- diag(6)
    for (j in 2:6) {
      for (i in seq_len(j - 1)) {
        name <- paste0("cor_state__", terms[i], "__", terms[j])
        correlation[i, j] <- correlation[j, i] <- refit$draws[s, name]
      }
    }
    scaled <- as.numeric(sds[s, ]) * x
    sqrt(drop(scaled %*% correlation %*% scaled))
  }, 1)
  logit <- as.numeric(refit$draws[, paste0("b_", terms)] %*% x)
  expected <- expected_scores(0.3, logit, sd_of_state, as.numeric(refit$draws[, "phi"]))
  expect_lt(abs(refit$scores$score - expected[["score"]]), 0.05)
  expect_lt(abs(refit$scores$predicted - expected[["predicted"]]), 0.02)

  # cross-validation: the scores of a fold are those of a refit without it, in the order of the rows
  without_compiling()
  folds <- suppressWarnings(kfold_run(fit, spec, folds = 3, seed = 42, evaluation, quick, cores = 4))
  expect_equal(folds$community, spec$data$community)
  expect_equal(attr(folds, "refits")$left_out, c("1", "2", "3"))
  with_state_6 <- fold_numbers(121, 3, seed = 42)
  with_state_6 <- which(with_state_6 == with_state_6[121])
  direct <- suppressWarnings(refit_without(fit, spec, with_state_6, evaluation, quick))$scores
  expect_equal(folds$score[with_state_6], direct$score)
  expect_gt(cor(folds$predicted, score_run(fit, spec, evaluation, refit = FALSE)$predicted), 0.9)
})

test_that("splines with zero-one inflation: refits make their basis from the data without the row", {
  skip_if_not_slow()
  california <- load_data("california")
  rows <- c(which(california$rate == 1)[1:5], setdiff(1:75, which(california$rate == 1)))
  spec <- small_spec(rows, list(data = "california", response = "zero_one_inflated_beta",
                                location = "splines", precision = "by_predictors"))
  fit <- quick_fit(spec)
  expect_same_log_lik(fit, spec)
  # the row farthest in the north, so that the range of the basis changes
  out <- which.max(spec$data$north)
  refit <- refit_and_keep(fit, spec, out, evaluation)
  without <- brms::standata(spec$formula, data = spec$data[-out, ], family = spec$family, prior = spec$priors)
  again <- brms::standata(refit$fit)
  for (element in c("Y", "X", "Zs_1_1", "Zs_2_1")) {
    expect_equal(again[[element]], without[[element]], tolerance = 1e-10, ignore_attr = TRUE, info = element)
  }
  expect_true(is.finite(refit$scores$score))
})

test_that("a Gaussian process predicts a left-out community at its position", {
  skip_if_not_slow()
  spec <- small_spec(1:80, list(data = "california", location = "gaussian_process",
                                prior_intercept = "normal(-1, 1)", prior_b = "normal(0, 2)"))
  fit <- quick_fit(spec)
  expect_same_log_lik(fit, spec)
  out <- which(spec$data$published_rate < 1)[10]
  refit <- refit_and_keep(fit, spec, out, evaluation)
  # the normal distribution of the effect there, given the effects of the others
  positions <- brms::standata(refit$fit)$Xgp_1
  here <- unlist(spec$data[out, c("east", "north")])
  squared <- as.matrix(dist(positions))^2
  squared_here <- colSums((t(positions) - here)^2)
  effects <- refit$draws[, grep("^zgp_", colnames(refit$draws))]
  moments <- vapply(seq_len(nrow(refit$draws)), function(s) {
    variance <- as.numeric(refit$draws[s, "sdgp_gpeastnorth"])^2
    scale <- 2 * as.numeric(refit$draws[s, "lscale_gpeastnorth"])^2
    covariance <- variance * exp(-squared / scale) + diag(1e-8, nrow(squared))
    here_covariance <- variance * exp(-squared_here / scale)
    effect <- t(chol(covariance)) %*% as.numeric(effects[s, ])
    solved <- solve(covariance, cbind(effect, here_covariance))
    c(sum(here_covariance * solved[, 1]), variance - sum(here_covariance * solved[, 2]))
  }, numeric(2))
  logit <- as.numeric(refit$draws[, paste0("b_", c("Intercept", predictors))] %*%
                        c(1, unlist(spec$data[out, predictors])))
  expected <- expected_scores(spec$data$published_rate[out], logit + moments[1, ],
                              sqrt(pmax(moments[2, ], 0)), as.numeric(refit$draws[, "phi"]))
  expect_lt(abs(refit$scores$score - expected[["score"]]), 0.05)
  expect_lt(abs(refit$scores$predicted - expected[["predicted"]]), 0.02)
})
