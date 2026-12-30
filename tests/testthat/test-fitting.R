# Tests of R/fitting.R: the convergence check and the compact draws on simulated draws (fast), and a small
# model that is compiled and sampled with Stan (slow).
#   CRIMEBAYES_SLOW=true Rscript -e 'pkgload::load_all(quiet = TRUE);
#     testthat::test_file("tests/testthat/test-fitting.R")'

evaluation <- read_settings("evaluation")

# independent normal draws, 4 chains of 1000: a converged fit
simulated_draws <- function(names) {
  draws <- array(withr::with_seed(7, rnorm(4000 * length(names))), c(1000, 4, length(names)))
  dimnames(draws) <- list(NULL, NULL, names)
  posterior::as_draws_array(draws)
}
parameters <- c("b_Intercept", "b_PctIlleg", "r_state[1,Intercept]", "zgp_1[1]")
check <- function(draws, divergent = 0, max_treedepth_hits = 0) {
  check_convergence(draws, divergent, max_treedepth_hits, evaluation)
}

test_that("independent draws pass the convergence check", {
  result <- check(simulated_draws(parameters))
  expect_true(result$passed)
  expect_lt(result$max_rhat, 1.01)
  expect_gt(result$min_bulk_ess, 3000)
  expect_gt(result$min_tail_ess, 3000)
  expect_equal(result$divergent, 0)
})

test_that("the values are those of posterior, over all parameters", {
  draws <- simulated_draws(parameters)
  result <- check(draws)
  each <- function(f) apply(unclass(draws), 3, f)
  expect_equal(result$max_rhat, max(each(posterior::rhat)), tolerance = 1e-5)
  expect_equal(result$min_bulk_ess, min(each(posterior::ess_bulk)), tolerance = 1e-5)
  expect_equal(result$min_tail_ess, min(each(posterior::ess_tail)), tolerance = 1e-5)
  expect_equal(result$worst_bulk_ess, names(which.min(each(posterior::ess_bulk))))
})

test_that("one chain somewhere else fails the check, and the parameter is named", {
  for (name in parameters) {
    draws <- simulated_draws(parameters)
    draws[, 2, name] <- draws[, 2, name] + 3
    result <- check(draws)
    expect_false(result$passed, info = name)
    expect_gt(result$max_rhat, 1.1)
    expect_equal(result$worst_rhat, name)
    expect_equal(result$worst_bulk_ess, name)
  }
})

test_that("lp__ and lprior are no parameters", {
  draws <- simulated_draws(c("b_Intercept", "lprior", "lp__"))
  draws[, 2, c("lprior", "lp__")] <- 50
  expect_true(check(draws)$passed)
})

test_that("a divergent transition fails the check, transitions at the largest treedepth are only counted", {
  result <- check(simulated_draws(parameters), divergent = 1, max_treedepth_hits = 5)
  expect_equal(result$divergent, 1)
  expect_equal(result$max_treedepth_hits, 5)
  expect_false(result$passed)
  expect_true(check(simulated_draws(parameters), max_treedepth_hits = 5)$passed)
})

test_that("fixed entries of a Cholesky factor are left out, any other parameter that never moves fails", {
  factor <- c("L_1[1,1]", "L_1[2,1]", "L_1[1,2]", "L_1[2,2]", "L_1[10,9]", "L_1[9,10]")
  draws <- simulated_draws(c("b_Intercept", factor))
  draws[, , "L_1[1,1]"] <- 1
  draws[, , c("L_1[1,2]", "L_1[9,10]")] <- 0
  expect_true(check(draws)$passed)
  for (stuck in c("b_Intercept", "L_1[2,1]", "L_1[2,2]", "L_1[10,9]")) {
    now <- draws
    now[, , stuck] <- 0.3
    result <- check(now)
    expect_false(result$passed, info = stuck)
    expect_identical(result$max_rhat, NA_real_, info = stuck)
    expect_equal(result$worst_rhat, stuck)
  }
})

test_that("the limits are those of the settings", {
  draws <- simulated_draws(parameters)
  strict <- function(...) read_settings("evaluation", changes = list(...))
  expect_false(check_convergence(draws, 0, 0, strict(ess_min = 1e6))$passed)
  result <- check_convergence(draws, 0, 0, strict(rhat_max = 1, ess_min = 300))
  expect_false(result$passed)
  # recorded, because the settings can change after the fit
  expect_equal(result[c("rhat_max", "ess_min")], list(rhat_max = 1, ess_min = 300))
})

test_that("the bulk and the tail ESS both have to reach the limit", {
  independent <- simulated_draws("b_Intercept")
  # blocks of small and large values: the extreme ones come in groups, the middle is as before
  poor_tail <- independent * rep(c(1, 3), each = 50, length.out = 1000)
  # each draw keeps half of the one before
  poor_bulk <- independent
  poor_bulk[] <- apply(unclass(independent), 2:3, stats::filter, filter = 0.5, method = "recursive")
  for (draws in list(poor_tail, poor_bulk)) {
    ess <- unlist(check(draws)[c("min_bulk_ess", "min_tail_ess")])
    limit <- function(ess_min) read_settings("evaluation", changes = list(ess_min = ess_min))
    expect_false(check_convergence(draws, 0, 0, limit(mean(ess)))$passed)
    expect_true(check_convergence(draws, 0, 0, limit(min(ess) - 1))$passed)
  }
  expect_lt(check(poor_tail)$min_tail_ess, check(poor_tail)$min_bulk_ess)
  expect_lt(check(poor_bulk)$min_bulk_ess, check(poor_bulk)$min_tail_ess)
})

test_that("compact draws are every k-th of every chain, with chain and iteration", {
  draws <- simulated_draws(c("b_Intercept", "r_state[1,Intercept]", "zgp_gpeastnorth[1]", "lprior", "lp__"))
  compact <- compact_draws(draws, n = 1000)
  # without the effects of single communities and lprior
  expect_named(compact, c("chain", "iteration", "b_Intercept", "r_state[1,Intercept]", "lp__"))
  expect_equal(compact$chain, rep(1:4, each = 250))
  expect_equal(compact$iteration, rep(seq(4, 1000, by = 4), 4))
  row <- which(compact$chain == 3 & compact$iteration == 40)
  drawn <- as.numeric(draws[40, 3, "r_state[1,Intercept]"])
  expect_equal(compact[row, "r_state[1,Intercept]"], signif(drawn, 4))
  # lp__ is in the hundreds or thousands and changes by single units: 4 digits would hide that
  draws[, , "lp__"] <- draws[, , "lp__"] + 1473.8
  expect_equal(compact_draws(draws)[row, "lp__"], round(as.numeric(draws[40, 3, "lp__"]), 2))
  # never more than n, and all if there are fewer
  expect_equal(nrow(compact_draws(draws, n = 900)), 800)
  expect_equal(nrow(compact_draws(draws, n = 1e5)), 4000)
})

test_that("a prior that brms ignores stops before anything is compiled", {
  spec <- model_spec(read_settings("model"))
  spec$priors <- spec$priors[spec$priors$class != "phi", ]
  expect_error(fit_model(spec, read_settings("sampling")), "prior_phi")
})

test_that("a chain that breaks off stops the fit: rstan only warns and goes on with the others", {
  local_mocked_bindings(check_priors = function(spec) character(), .package = "crimebayes")
  local_mocked_bindings(brm = function(...) simulated_draws(parameters)[, 1:3, ], .package = "brms")
  expect_error(fit_model(list(), read_settings("sampling")), "only 3 of 4 chains")
  expect_no_error(fit_model(list(), read_settings("sampling", changes = list(chains = 3))))
})

# 200 communities, 500 iterations: compiled and sampled once, by the first slow test
small_spec <- function() {
  spec <- model_spec(read_settings("model"))
  spec$data <- spec$data[1:200, ]
  spec
}
small_sampling <- read_settings("sampling", changes = list(iter = 500, warmup = 250, max_treedepth = 11))
small_fit <- local({
  fit <- NULL
  function() {
    # so few draws make Stan warn about the ESS
    if (is.null(fit)) fit <<- suppressWarnings(fit_model(small_spec(), small_sampling))
    fit
  }
})

test_that("a pooled model is sampled with the given settings and predicts the rates", {
  skip_if_not_slow()
  fit <- small_fit()
  expect_s3_class(fit, "brmsfit")
  expect_equal(nrow(fit$data), 200)
  draws <- posterior::as_draws_array(fit)
  expect_equal(dim(draws)[1:2], c(250, 4))
  arguments <- fit$fit@stan_args[[1]]
  expect_equal(arguments$control[c("adapt_delta", "max_treedepth")],
               list(adapt_delta = 0.95, max_treedepth = 11))
  expect_equal(as.numeric(arguments$seed), 42)
  # nearly the predictions of a linear regression of the same rates
  linear <- lm(rate ~ ., fit$data)
  expect_gt(cor(colMeans(brms::posterior_epred(fit)), fitted(linear)), 0.95)
})

test_that("diagnose reads a real fit, and ess_min of 1e6 fails it", {
  skip_if_not_slow()
  result <- diagnose(small_fit(), evaluation)
  expect_named(result, c("max_rhat", "worst_rhat", "min_bulk_ess", "worst_bulk_ess", "min_tail_ess",
                         "worst_tail_ess", "divergent", "max_treedepth_hits", "rhat_max", "ess_min",
                         "passed"))
  expect_lt(result$max_rhat, 1.05)
  expect_gt(result$min_bulk_ess, 100)
  strict <- diagnose(small_fit(), read_settings("evaluation", changes = list(ess_min = 1e6)))
  expect_false(strict$passed)
  expect_equal(strict$min_bulk_ess, result$min_bulk_ess)
})

test_that("a run folder holds the records of a real fit, with draws under 2 MB", {
  skip_if_not_slow()
  local_mocked_bindings(fit_model = function(spec, sampling, prior_only = FALSE) small_fit(),
                        git_describe = function(...) "1ebd188", .package = "crimebayes")
  plan <- read_plan(file.path(read_settings("paths")$experiments_dir, "01_us_models"))
  run <- fit_run(plan, "r01_pooled", out_dir = withr::local_tempdir())
  expect_equal(run$diagnostics, diagnose(small_fit(), evaluation))
  expect_lt(file.size(run$paths$draws), 2e6)
  expect_equal(nrow(readRDS(run$paths$draws)), 1000)
  slowest <- max(rowSums(rstan::get_elapsed_time(small_fit()$fit)))
  expect_equal(run$info$seconds_sampling, slowest, tolerance = 0.1)
  expect_equal(brms::fixef(load_fit(run)), brms::fixef(small_fit()))
})

test_that("prior_only samples from the priors and not from the posterior", {
  skip_if_not_slow()
  spec <- small_spec()
  fit <- suppressWarnings(fit_model(spec, small_sampling, prior_only = TRUE))
  draws <- posterior::as_draws_df(fit)
  # normal(0, 4) and gamma(2, 0.1); the posterior SD of a coefficient is below 1
  expect_equal(sd(draws$b_PctIlleg), 4, tolerance = 0.2)
  expect_equal(mean(draws$phi), 20, tolerance = 0.2)
})
