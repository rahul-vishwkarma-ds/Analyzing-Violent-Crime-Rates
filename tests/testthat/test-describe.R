# Tests of R/describe.R, with made-up draws whose shares and effects are known. The slow test of
# test-scripts.R compares the effect of the location with that of brms for a real fit.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-describe.R")'

# draws of rates that are nearly certain: `rates` has a row per draw and a column per community
certain <- function(rates) {
  list(mu = pmin(pmax(rates, 1e-4), 1 - 1e-4), phi = matrix(1e8, nrow(rates), ncol(rates)))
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
  inside <- apply(sets, 1, function(observed) {
    shares <- predictive_shares(parameters, observed, 0.95)
    mean(shares$observed >= shares$lower & shares$observed <= shares$upper)
  })
  # a little more than 95 %, because a share is a whole number of communities
  expect_gt(mean(inside), 0.94)
  expect_lt(mean(inside), 0.99)
  shares <- predictive_shares(parameters, sets[1, ], 0.95)
  expect_equal(sum(shares$predicted), 1)
  # about 7 % of the rates are 1
  expect_gt(share_of(shares, "predicted", 0.95), 0.07)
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

test_that("describe_run writes its two tables and nothing else, each time the same", {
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
                  file.path(run$folder, "evaluation", c("predictive.csv", "location_effect.csv")))
  expect_equal(described$metrics, run$metrics)
  effect <- read.csv(run$paths$location_effect)
  expect_equal(effect$community, load_data("california")$community)
  expect_equal(effect$mean, rep(qlogis(0.3) + 1, 278))
  expect_equal(sum(read.csv(run$paths$predictive)$observed), 1)
  describe_run(run)
  expect_equal(md5(run$folder), after)

  # a model without a location has no such effect
  run <- describe_run(recorded_run(plan, "r01_no_location", out))
  expect_true(file.exists(run$paths$predictive))
  expect_false(file.exists(run$paths$location_effect))
})

test_that("a run without a fit cannot be described", {
  plan <- plan_of("01_us_models")
  out <- withr::local_tempdir()
  expect_error(describe_run(recorded_run(plan, "r01_pooled", out)), "fits are not in git")
  expect_error(describe_run(open_run(file.path(out, "r02_pooled_ten"))), "r02_pooled_ten is not fitted")
})
