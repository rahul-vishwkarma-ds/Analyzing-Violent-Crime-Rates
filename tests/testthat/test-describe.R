# Tests of R/describe.R, with made-up draws whose shares and effects are known. The slow test of
# test-scripts.R compares the effect of the location with that of brms for a real fit.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-describe.R")'

keep_data_in_memory()

# draws of rates that are nearly certain: `rates` has a row per draw and a column per community
certain <- function(rates) {
  list(mu = pmin(pmax(rates, 1e-4), 1 - 1e-4), phi = matrix(1e8, nrow(rates), ncol(rates)))
}
predictive_shares <- function(parameters, published, interval) {
  share_table(published, simulated_rates(parameters, length(published))$counts, interval)
}
share_of <- function(shares, column, from) {
  shares[[column]][match(round(100 * from), round(100 * shares$from))]
}

test_that("shares are those of a count by hand, with 0 and 1 in the first and the last bin", {
  observed <- c(0, 0.04, 0.05, 0.5, 0.95, 1)
  # the second draw predicts 0.5 for all
  shares <- predictive_shares(function(rows) certain(rbind(observed, rep(0.5, 6))[, rows]), observed, 0.95)
  expect_named(shares, c("from", "to", "observed", "predicted", "lower", "upper"))
  expect_equal(shares$from, (0:19) / 20)
  expect_equal(shares$to, (1:20) / 20)
  expect_equal(share_of(shares, "observed", c(0, 0.05, 0.1, 0.5, 0.95)), c(2, 1, 0, 1, 2) / 6)
  expect_equal(share_of(shares, "predicted", c(0, 0.05, 0.1, 0.5, 0.95)), c(1, 0.5, 0, 3.5, 1) / 6)
  # of two draws, 2.5 and 97.5 % lie that far between them
  expect_equal(share_of(shares, "lower", c(0, 0.5)), c(0.025 * 2, 1 + 0.025 * 5) / 6)
  expect_equal(share_of(shares, "upper", c(0, 0.5)), c(0.975 * 2, 1 + 0.975 * 5) / 6)
})

test_that("predicted rates are rounded like the published ones before they are counted", {
  # 0.0497 would be published as 0.05, which belongs to the second bin
  draws <- function(rows) certain(matrix(0.0497, 1, 2)[, rows, drop = FALSE])
  shares <- predictive_shares(draws, c(0.05, 0.05), 0.95)
  expect_equal(share_of(shares, "observed", c(0, 0.05)), c(0, 1))
  expect_equal(share_of(shares, "predicted", c(0, 0.05)), c(0, 1))
})

test_that("rates that come from the model itself lie inside the intervals, also in blocks", {
  n <- 200
  parameters <- function(rows) {
    full <- function(x) matrix(x, 200, length(rows), byrow = TRUE)
    list(mu = full(seq(0.05, 0.6, length.out = n)[rows]), phi = full(rep(6, length(rows))),
         zoi = full(rep(0.1, length(rows))), coi = full(rep(0.7, length(rows))))
  }
  withr::local_seed(3)
  sets <- round(drawn_rate(parameters(seq_len(n)))[1:20, ], 2)
  counts <- simulated_rates(parameters, n)$counts
  inside <- apply(sets, 1, function(observed) {
    shares <- share_table(observed, counts, 0.95)
    mean(shares$observed >= shares$lower & shares$observed <= shares$upper)
  })
  # a little more than 95 %, because a share is a whole number of communities
  expect_gt(mean(inside), 0.94)
  expect_lt(mean(inside), 0.99)
  shares <- share_table(sets[1, ], counts, 0.95)
  expect_equal(sum(shares$predicted), 1)
  # about 7 % of the rates are 1
  expect_gt(share_of(shares, "predicted", 0.95), 0.07)
})

test_that("the slopes of a record are those of regressions, for the published and the simulated rates", {
  published <- c(0, 0.13, 0.4, 0.55, 1)
  # three draws of nearly certain rates, which are published as 0.05 and so on
  rates <- rbind(c(0.0497, 0.2, 0.3, 0.7, 0.9), c(0.1, 0.1, 0.5, 0.4, 0.8), c(0.2, 0.3, 0.35, 0.6, 0.6))
  record <- slope_record(published, simulated_rates(function(rows) certain(rates[, rows]), 5), 0.95)
  expect_named(record, c("over_published", "over_published_simulated", "lower", "upper", "over_predicted"))
  predicted <- colMeans(rates)
  slope <- function(y, x) unname(coef(lm(y ~ x))[2])
  expect_equal(record$over_published, slope(published - predicted, published), tolerance = 1e-6)
  expect_equal(record$over_predicted, slope(published - predicted, predicted), tolerance = 1e-6)
  simulated <- apply(round(rates, 2), 1, function(y) slope(y - predicted, y))
  expect_equal(record$over_published_simulated, mean(simulated), tolerance = 1e-4)
  ends <- quantile(simulated, c(0.025, 0.975), names = FALSE)
  expect_equal(c(record$lower, record$upper), ends, tolerance = 1e-4)
})

test_that("a model that is right has a rising line over the published rate, and none over the predicted", {
  n <- 450   # three blocks
  mu <- seq(0.05, 0.6, length.out = n)
  zoi <- rep(c(0, 0.2), length.out = n)
  parameters <- function(rows) {
    full <- function(x) matrix(x, 300, length(rows), byrow = TRUE)
    list(mu = full(mu[rows]), phi = full(rep(6, length(rows))), zoi = full(zoi[rows]),
         coi = full(rep(0.7, length(rows))))
  }
  withr::local_seed(5)
  published <- round(drawn_rate(parameters(seq_len(n)))[1, ], 2)
  simulated <- simulated_rates(parameters, n)
  record <- slope_record(published, simulated, 0.95)
  mean_rate <- zoi * 0.7 + (1 - zoi) * mu
  expect_equal(simulated$predicted, mean_rate)
  # the line rises by the share of the variance that no model can predict
  unpredictable <- zoi * 0.7 + (1 - zoi) * (mu^2 + mu * (1 - mu) / 7) - mean_rate^2
  expect_equal(record$over_published_simulated, mean(unpredictable) / (mean(unpredictable) + var(mean_rate)),
               tolerance = 0.01)
  expect_gt(record$lower, 0.3)
  expect_gt(record$over_published, record$lower)
  expect_lt(record$over_published, record$upper)
  expect_lt(abs(record$over_predicted), 0.2)
})

test_that("the effect of the location is what the predictors leave of the logit of the mean", {
  data <- data.frame(community = c("A city", "B town", "C, city"), PctIlleg = c(0, 0.5, 1), east = 1:3)
  draws <- cbind(b_Intercept = c(-1, -2), b_PctIlleg = c(2, 4), b_phi_PctIlleg = c(50, 60), phi = c(5, 6))
  effect <- rbind(c(0.3, 0, -1), c(0.5, 0.2, -1))
  mu <- plogis(rbind(-1 + 2 * data$PctIlleg, -2 + 4 * data$PctIlleg) + effect)
  expect_equal(location_effect(mu, draws, data),
               data.frame(community = data$community, mean = c(0.4, 0.1, -1),
                          sd = c(sd(c(0.3, 0.5)), sd(c(0, 0.2)), 0)))
})

# replaces the fit of a run by draws of 40 iterations in which all rates are about 0.3
without_fit <- function(.env = parent.frame()) {
  local_mocked_bindings(
    load_fit = function(run) {
      draws <- posterior::as_draws_matrix(cbind(b_Intercept = rep(-1, 40)))
      structure(list(draws = draws), class = "made_up")
    },
    check_same_data = function(fit, spec) NULL,
    draws_of = function(fit) fit$draws,
    parameter_draws = function(prepared, rows = NULL) {
      columns <- if (is.null(rows)) 278 else length(rows)
      list(mu = matrix(0.3, 40, columns), phi = matrix(20, 40, columns))
    }, .package = "crimebayes", .env = .env)
  local_mocked_bindings(prepare_predictions = function(...) NULL, .package = "brms", .env = .env)
}

test_that("describe_run writes its three files and nothing else, each time the same", {
  without_fit()
  out <- withr::local_tempdir()
  plan <- plan_of("02_california_location")
  md5 <- function(folder) tools::md5sum(list.files(folder, recursive = TRUE, full.names = TRUE))
  run <- recorded_run(plan, "r02_splines", out, scores = scores_of(plan))
  before <- md5(run$folder)
  described <- describe_run(run)
  after <- md5(run$folder)
  expect_equal(after[names(before)], before)
  expect_setequal(setdiff(names(after), names(before)),
                  file.path(run$folder, "evaluation",
                            c("predictive.csv", "residual_slope.json", "location_effect.csv")))
  expect_equal(described$metrics, run$metrics)
  effect <- read.csv(run$paths$location_effect)
  expect_equal(effect$community, load_data("california")$community)
  expect_equal(effect$mean, rep(qlogis(0.3) + 1, 278))
  expect_equal(sum(read.csv(run$paths$predictive)$observed), 1)
  # all rates are predicted as 0.3, so the residuals are the rates themselves
  slopes <- read_record(run$paths$residual_slope)
  expect_equal(unlist(slopes[c("over_published", "over_published_simulated")], use.names = FALSE), c(1, 1))
  describe_run(run)
  expect_equal(md5(run$folder), after)

  # a model without a location has no such effect
  run <- describe_run(recorded_run(plan, "r01_no_location", out))
  expect_true(file.exists(run$paths$predictive))
  expect_false(file.exists(run$paths$location_effect))
})

test_that("the intervals of a description have the probability of the settings", {
  without_fit()
  run <- recorded_run(plan_of("01_us_models"), "r01_pooled", withr::local_tempdir())
  width <- function() {
    shares <- read.csv(describe_run(run)$paths$predictive)
    sum(shares$upper - shares$lower)
  }
  usual <- width()
  with_interval(0.5)
  expect_lt(width(), 0.6 * usual)
})

test_that("a run without a fit cannot be described", {
  plan <- plan_of("01_us_models")
  out <- withr::local_tempdir()
  expect_error(describe_run(recorded_run(plan, "r01_pooled", out)), "fits are not in git")
  expect_error(describe_run(open_run(file.path(out, "r02_pooled_ten"))), "r02_pooled_ten is not fitted")
})
