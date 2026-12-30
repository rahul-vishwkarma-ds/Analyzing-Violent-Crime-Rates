# Tests of R/predictors.R: ranking by t-statistic, correlation filter, the three predictor sets.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-predictors.R")'

us <- load_data("us")
candidates <- names(us)[-(1:3)]

largest_correlation <- function(names) {
  correlations <- abs(cor(us[names]))
  diag(correlations) <- 0
  max(correlations)
}

test_that("five and ten are the predictors of the original, in its order", {
  old <- readRDS(file.path(project_root(), "archive", "rerun_2026", "data", "processed_data",
                           "features_list.rds"))
  expect_identical(predictor_set(us, "five"), old$five)
  expect_identical(predictor_set(us, "ten"), old$ten)
})

test_that("the ranking scores every candidate by the absolute t value of a simple regression", {
  ranking <- rank_predictors(us)
  expect_named(ranking, c("predictor", "score"))
  expect_setequal(ranking$predictor, candidates)
  expect_false(is.unsorted(rev(ranking$score)))
  # a predictor that rises with the rate and one that falls with it
  for (name in c("PctIlleg", "PctKids2Par")) {
    fit <- summary(lm(us$rate ~ us[[name]]))
    expect_equal(ranking$score[ranking$predictor == name], abs(fit$coefficients[2, "t value"]), info = name)
  }
})

test_that("no pair of the predictors that stay correlates more than the cutoff", {
  kept <- filter_correlated(us)
  expect_lte(largest_correlation(kept), 0.7)
  expect_true(all(kept %in% candidates))
  expect_lte(largest_correlation(filter_correlated(us, cutoff = 0.5)), 0.5)
  expect_gt(length(filter_correlated(us, cutoff = 0.9)), length(kept))
})

test_that("the target is not part of the correlation matrix", {
  # a and b correlate 0.5 and both stay. The target correlates 0.8 with a: in the matrix, it would push a out.
  e1 <- c(1, 1, 1, 1, -1, -1, -1, -1)
  e2 <- c(1, 1, -1, -1, 1, 1, -1, -1)
  e3 <- c(1, -1, 1, -1, 1, -1, 1, -1)
  toy <- data.frame(rate = 0.8 * e1 + 0.6 * e3, state = 1, community = letters[1:8],
                    a = e1, b = 0.5 * e1 + sqrt(0.75) * e2)
  expect_identical(filter_correlated(toy), c("a", "b"))
})

test_that("filtered is the five best of the ranking among the predictors that stay", {
  filtered <- predictor_set(us, "filtered")
  ranked <- rank_predictors(us)$predictor
  expect_length(filtered, 5)
  expect_lte(largest_correlation(filtered), 0.7)
  expect_identical(filtered, ranked[ranked %in% filter_correlated(us)][1:5])
  expect_identical(predictor_set(us, "filtered", cutoff = 0.5),
                   ranked[ranked %in% filter_correlated(us, cutoff = 0.5)][1:5])
})

test_that("there are only the three sets", {
  expect_error(predictor_set(us, "seven"), "should be one of")
})

test_that("the sets are those of the US: a table with positions stops", {
  california <- load_data("california")
  expect_error(rank_predictors(california), "California table.*load_data\\(\"us\"\\)")
  expect_error(filter_correlated(california), "California table")
  for (set in c("five", "ten", "filtered")) expect_error(predictor_set(california, set), "California table")
})

test_that("a set with too few predictors stops instead of being filled with NA", {
  small <- us[c("rate", "state", "community", "PctIlleg", "racePctWhite", "PctKids2Par")]
  expect_error(predictor_set(small, "five"), "'five' needs 5 predictors, but only 3 are left")
  expect_error(predictor_set(us, "filtered", cutoff = 0.05), "'filtered' needs 5 predictors")
})
