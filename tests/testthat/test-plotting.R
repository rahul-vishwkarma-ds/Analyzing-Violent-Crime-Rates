# Tests of R/plotting.R: what the figures show, with made-up records. How they look has to be seen by eye.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-plotting.R")'

keep_data_in_memory()
us <- plan_of("01_us_models")
california <- plan_of("02_california_location")
# what the layers of a plot draw, one data frame each
layers <- function(plot) ggplot2::ggplot_build(plot)$data

# draws as compact_draws() gives them: 2 chains of 10, `values` are the constant parameters
some_draws <- function(values) {
  data.frame(chain = rep(1:2, each = 10), iteration = rep(1:10, 2), as.list(values), check.names = FALSE)
}

# a table as in comparison.json
made_up_comparisons <- data.frame(
  better = c("r06_hierarchical", "r02_pooled_ten", "r05_zero_one_inflated"),
  than = c("r01_pooled", "r01_pooled", "r04_varying_precision"), interval = c(0.95, 0.95, 0.975),
  decides = c(TRUE, FALSE, FALSE), planned = TRUE, difference = c(10, -5, 3), se = 2, low = c(6, -9, -2),
  high = c(14, -1, 8),
  factor = 1, shown = c(TRUE, TRUE, FALSE), marked = c(FALSE, FALSE, TRUE))

test_that("the figure of the differences has every comparison with its interval", {
  plot <- plot_differences(made_up_comparisons)
  drawn <- layers(plot)
  points <- drawn[[3]]
  ends <- drawn[[2]]
  expect_equal(sort(points$x), c(-5, 3, 10))
  expect_equal(sort(ends$xmin), c(-9, -2, 6))
  expect_equal(sort(ends$xmax), c(-1, 8, 14))
  # names in words, with the probability of the interval
  words <- levels(plot$data$pair)
  expect_match(words, "hierarchical \u2212 pooled \\(95 %\\)", all = FALSE)
  expect_match(words, "zero-one inflated \u2212 varying precision \\(97.5 %\\)", all = FALSE)
  # the first of the plan is on top
  below <- points[points$PANEL == 2, ]
  expect_gt(below$y[below$x == -5], below$y[below$x == 3])
})

test_that("comparisons that were added later stand apart, below the planned ones", {
  later <- transform(made_up_comparisons[1, ], than = "r08_report_pooled", decides = FALSE, planned = FALSE,
                     difference = 7)
  plot <- plot_differences(rbind(later, made_up_comparisons))
  layout <- ggplot2::ggplot_build(plot)$layout$layout
  expect_equal(as.character(layout$group[order(layout$ROW)]),
               c("decides on the statement", "other questions", "added later"))
  points <- layers(plot)[[3]]
  expect_equal(points$x[points$PANEL == 3], 7)
  # a plan without later comparisons has no such part
  expect_equal(nrow(ggplot2::ggplot_build(plot_differences(made_up_comparisons))$layout$layout), 2)
})

test_that("a comparison is shown better, shown worse, not shown or marked, and each looks different", {
  # the same numbers, once above and once below 0, and one with 0 inside
  table <- made_up_comparisons[c(1, 1, 1, 1), ]
  table$low <- c(6, -14, -2, 6)
  table$high <- c(14, -6, 8, 14)
  table$shown <- c(TRUE, TRUE, FALSE, FALSE)
  table$marked <- c(FALSE, FALSE, FALSE, TRUE)
  results <- c("shown better", "shown worse", "not shown", "marked, not reliable")
  expect_equal(as.character(comparison_result(table)), results)
  table$than <- c("r01_pooled", "r02_pooled_ten", "r03_pooled_filtered", "r04_varying_precision")
  plot <- plot_differences(table)
  expect_equal(as.character(plot$data$result), results)
  built <- ggplot2::ggplot_build(plot)
  expect_equal(nrow(unique(built$data[[3]][c("shape", "fill")])), 4)
  # the legend has all four, also those that do not occur
  legend <- function(plot) ggplot2::ggplot_build(plot)$plot$scales$get_scales("shape")$get_labels()
  expect_equal(legend(plot_differences(table[1, ])), results)
})

test_that("residuals come from the scores that decide: those of the folds, if there are any", {
  out <- withr::local_tempdir()
  scores <- scores_of(california)
  folds <- transform(scores, predicted = predicted + 0.1)
  run <- recorded_run(california, "r01_no_location", out, scores = scores)
  with_folds <- recorded_run(california, "r02_splines", out, scores = scores, folds = folds)
  report <- recorded_run(california, "r04_report_splines", out, scores = scores)
  points <- layers(plot_residuals(run, with_folds, report))[[2]]
  residual <- scores$rate - scores$predicted
  expect_equal(points$y, c(residual, residual - 0.1, residual))
  # the runs stand next to each other, the report's in another colour
  colours <- tapply(points$colour, points$PANEL, unique)
  expect_equal(colours[[1]], colours[[2]])
  expect_false(colours[[3]] == colours[[1]])
})

test_that("residuals are drawn over the predicted rate, with the mean of each tenth of the communities", {
  out <- withr::local_tempdir()
  scores <- scores_of(us, communities = 45)
  folds <- transform(scores, predicted = rev(predicted))
  run <- recorded_run(us, "r01_pooled", out, scores = scores)
  drawn <- layers(plot_residuals(run))
  expect_equal(drawn[[1]]$yintercept, 0)
  expect_equal(drawn[[2]]$x, scores$predicted)
  # 45 communities: the tenths have 4 or 5 of them, those with the lowest predictions first
  means <- drawn[[4]]
  expect_equal(nrow(means), 10)
  lowest <- order(scores$predicted)[1:4]
  residual <- (scores$rate - scores$predicted)[lowest]
  expect_equal(c(means$x[1], means$y[1]), c(mean(scores$predicted[lowest]), mean(residual)))
  expect_equal(drawn[[3]]$ymax[1] - means$y[1], 1.959964 * sd(residual) / 2, tolerance = 1e-6)
  expect_equal(means$y[1] - drawn[[3]]$ymin[1], 1.959964 * sd(residual) / 2, tolerance = 1e-6)
  # two runs, the second one with folds: each panel has its own predictions and means
  with_folds <- recorded_run(us, "r02_pooled_ten", out, scores = scores, folds = folds)
  both <- layers(plot_residuals(run, with_folds))
  expect_equal(both[[2]]$x, c(scores$predicted, folds$predicted))
  expect_equal(both[[4]]$y[both[[4]]$PANEL == 1], means$y)
  expect_equal(both[[4]]$x[both[[4]]$PANEL == 2], means$x)
  expect_false(isTRUE(all.equal(both[[4]]$y[both[[4]]$PANEL == 2], means$y)))
})

test_that("figures name the interval of the settings, and the intervals they calculate have it", {
  out <- withr::local_tempdir()
  run <- recorded_run(us, "r01_pooled", out, scores = scores_of(us))
  simulated <- withr::with_seed(1, matrix(round(runif(2000), 2), 50))
  write_table(share_table(simulated[1, ], bin_counts(simulated), 0.95), run$paths$predictive)
  figures <- function() {
    prior <- plot_prior_predictive(list(r01_pooled = simulated), simulated[1, ])
    residuals <- plot_residuals(run)
    legend <- function(plot) plot$scales$get_scales("colour")$labels("model")
    list(text = c(legend(plot_predictive(run)), legend(prior), residuals$labels$caption),
         prior = with(prior$data, sum(upper - lower)),
         residuals = with(residuals$layers[[3]]$data, sum(high - low)))
  }
  usual <- figures()
  expect_match(usual$text, "95 % interval", fixed = TRUE)
  with_interval(0.5)
  changed <- figures()
  expect_match(changed$text, "50 % interval", fixed = TRUE)
  expect_lt(changed$prior, 0.6 * usual$prior)
  expect_equal(changed$residuals / usual$residuals, qnorm(0.75) / qnorm(0.975))
})

test_that("the predictive figure has the observed and the predicted shares of the record", {
  run <- recorded_run(us, "r01_pooled", withr::local_tempdir())
  shares <- data.frame(from = (0:19) / 20, to = (1:20) / 20, observed = (20:1) / 210, predicted = 0.05,
                       lower = 0.03, upper = 0.08)
  write_table(shares, run$paths$predictive)
  drawn <- layers(plot_predictive(run))
  expect_equal(drawn[[1]]$ymax, shares$observed)
  expect_equal(drawn[[2]]$ymin, rep(0.03, 20))
  expect_equal(drawn[[2]]$ymax, rep(0.08, 20))
  expect_equal(drawn[[3]]$y, rep(0.05, 20))
})

test_that("the effect of a state is that for a community with average predictors", {
  run <- recorded_run(us, "r06_hierarchical", withr::local_tempdir())
  data <- data_of(us)
  terms <- c("Intercept", predictor_set(data, "five"))
  names <- c(outer(unique(data$state), terms, function(state, term) sprintf("r_state[%d,%s]", state, term)))
  draws <- some_draws(setNames(numeric(length(names)), names))
  draws[["r_state[6,Intercept]"]] <- rep(c(0.5, 1.5), 10)
  draws[["r_state[6,PctIlleg]"]] <- 2
  draws[["r_state[2,Intercept]"]] <- 7
  saveRDS(draws, run$paths$draws)
  effects <- state_effects(run)
  expect_equal(effects$effect[effects$state == 6], 1 + 2 * mean(data$PctIlleg))
  expect_equal(sort(unique(effects$effect)), c(0, 1 + 2 * mean(data$PctIlleg), 7))

  plot <- plot_state_map(run)
  region <- unique(plot$data[c("region", "effect")])
  expect_equal(region$effect[region$region == "california"], 1 + 2 * mean(data$PctIlleg))
  # both parts of a state that has two, and no colour for states without a community
  expect_equal(region$effect[region$region == "north carolina"], 0)
  expect_setequal(region$region[is.na(region$effect)], c("illinois", "michigan", "montana", "nebraska"))
  expect_equal(nrow(region), 49)   # 48 states and the District of Columbia
  # the 3 communities of Alaska are in the data but not on the map
  expect_match(plot$labels$caption, "Alaska")
  # a model without state effects has no such map
  expect_error(plot_state_map(recorded_run(us, "r01_pooled", withr::local_tempdir())), "no state effects")
})

test_that("the map of California has every community at its position, with one scale for all runs", {
  out <- withr::local_tempdir()
  table <- data_of(california)
  effect <- data.frame(community = table$community, mean = seq(-0.3, 0.3, length.out = 278), sd = 0.1)
  runs <- lapply(c("r02_splines", "r04_report_splines"), recorded_run, plan = california, out = out)
  write_table(effect, runs[[1]]$paths$location_effect)
  write_table(transform(effect, mean = 2 * mean), runs[[2]]$paths$location_effect)
  points <- layers(plot_california(runs[[1]], runs[[2]]))[[2]]
  whole <- points[points$PANEL == 1, ]
  expect_equal(nrow(whole), 278)
  south <- which.min(table$latitude)
  expect_equal(whole$x[which.min(whole$y)], table$longitude[south])
  # the largest effect of all runs is the end of the scale, but not one that is larger than 1
  ends <- function() plot_california(runs[[1]], runs[[2]])$scales$get_scales("fill")$limits
  expect_equal(ends(), c(-0.6, 0.6))
  effect$mean[1:2] <- c(4, 1)
  write_table(effect, runs[[1]]$paths$location_effect)
  expect_equal(ends(), c(-1, 1))
  points <- layers(plot_california(runs[[1]]))[[2]]
  colour_of <- function(i) points$fill[points$x == table$longitude[i] & points$y == table$latitude[i]][1]
  expect_equal(colour_of(1), colour_of(2))
  expect_false(colour_of(1) == colour_of(3))
  # the table of another set of communities is not drawn
  write_table(effect[278:1, ], runs[[1]]$paths$location_effect)
  expect_error(plot_california(runs[[1]]), "other communities")
})

test_that("the trace shows the coefficients, the spreads and the parameters with the worst Rhat and ESS", {
  run <- recorded_run(us, "r04_varying_precision", withr::local_tempdir())
  draws <- some_draws(c(b_Intercept = 1, b_PctIlleg = 2, b_phi_PctIlleg = 3, "r_state[6,Intercept]" = 4,
                        phi = 5, sd_state__PctIlleg = 6, "r_state[7,Intercept]" = 7, Intercept = 8, lp__ = 9))
  saveRDS(draws, run$paths$draws)
  shown <- function() sort(unique(layers(plot_trace(open_run(run$folder)))[[1]]$y))
  expect_equal(shown(), c(1, 2, 5, 6))
  worst <- list(worst_rhat = "r_state[7,Intercept]", worst_bulk_ess = "zgp_1[3]")
  write_record(modifyList(run$diagnostics, worst), run$paths$diagnostics)
  expect_equal(shown(), c(1, 2, 5, 6, 7))
  # brms also has the intercept of the centred predictors, which is another parameter than b_Intercept
  write_record(modifyList(run$diagnostics, list(worst_bulk_ess = "Intercept")), run$paths$diagnostics)
  expect_equal(shown(), c(1, 2, 5, 6, 8))
  # one line per chain and parameter, over the iterations
  lines <- layers(plot_trace(run))[[1]]
  expect_equal(nrow(unique(lines[c("PANEL", "group")])), 2 * 4)
  expect_equal(sort(unique(lines$x)), 1:10)
})

test_that("parameters have plain names", {
  named <- c("Intercept" = "Intercept, predictors centred", "b_Intercept" = "Intercept",
             "b_PctIlleg" = "PctIlleg", "phi" = "precision", "b_coi_PctIlleg" = "PctIlleg (coi)",
             "Intercept_phi" = "Intercept, predictors centred (phi)",
             "Intercept_zoi" = "Intercept, predictors centred (zoi)",
             "Intercept_coi" = "Intercept, predictors centred (coi)",
             "r_state[6,PctKids2Par]" = "state 6: PctKids2Par",
             "r_state[36,Intercept]" = "state 36: Intercept",
             "sd_state__PctIlleg" = "SD of states: PctIlleg",
             "cor_state__PctKids2Par__PctIlleg" = "correlation: PctKids2Par, PctIlleg")
  expect_equal(parameter_name(names(named)), unname(named))
})

test_that("the file of a trace is small", {
  run <- recorded_run(us, "r02_pooled_ten", withr::local_tempdir())
  # the draws that a run keeps, as noise, which needs the most space
  names <- c("b_Intercept", paste0("b_", LETTERS[1:7]), "phi")
  draws <- withr::with_seed(1, matrix(rnorm(1000 * length(names)), 1000, dimnames = list(NULL, names)))
  saveRDS(data.frame(chain = rep(1:4, each = 250), iteration = rep(8 * 1:250, 4), draws), run$paths$draws)
  drawn <- suppressMessages(draw_figures(run))
  expect_equal(basename(drawn), "trace.png")
  expect_lt(file.size(drawn), 150e3)
})

test_that("the prior predictive figure has the shares of the simulated data sets", {
  # two data sets of four communities, of which 1 and 3 are below 0.05
  simulated <- rbind(c(0.01, 0.5, 0.5, 0.5), c(0, 0.02, 0.044, 0.5))
  plot <- plot_prior_predictive(list(r01_pooled = simulated, r02_pooled_ten = simulated[, 4:1]),
                                published = c(0, 1, 0.5, 0.5))
  drawn <- layers(plot)
  first <- function(i) drawn[[i]][drawn[[i]]$PANEL == 1, ]
  expect_equal(first(1)$ymax[c(1, 11, 20)], c(0.25, 0.5, 0.25))
  expect_equal(first(3)$y[c(1, 11)], c(0.5, 0.5))
  expect_equal(nlevels(drawn[[1]]$PANEL), 2)
})

# a run folder with everything that git holds, as described on the cluster
complete_run <- function(plan, label, out) {
  data <- data_of(plan)
  terms <- c("Intercept", predictor_set(data_of(us), "five"))
  effects <- c(outer(unique(data$state), terms, function(state, term) sprintf("r_state[%d,%s]", state, term)))
  run <- recorded_run(plan, label, out, scores = scores_of(plan),
                      draws = some_draws(c(b_Intercept = 1, setNames(seq_along(effects) / 1000, effects))))
  write_table(share_table(scores_of(plan)$rate, matrix(1, 3, 20), 0.95), run$paths$predictive)
  if (run$model$location != "none") {
    write_table(data.frame(community = data$community, mean = 0.1, sd = 0.1), run$paths$location_effect)
  }
  run
}

test_that("the figures of a run are drawn from its records alone", {
  # without writing the files, which takes most of the time; the slow test of test-scripts.R writes them
  local_mocked_bindings(save_figure = function(plot, path, ...) {
    expect_s3_class(plot, "ggplot")
    path
  }, .package = "crimebayes")
  out <- withr::local_tempdir()
  always <- c("trace.png", "predictive.png", "residuals.png")
  run <- complete_run(us, "r06_hierarchical", out)
  expect_setequal(draw_figures(run), file.path(run$folder, "evaluation", c(always, "state_map.png")))
  run <- complete_run(california, "r02_splines", out)
  expect_setequal(basename(draw_figures(run)), c(always, "california.png"))
  # what is not there yet is left out with a message that names the file
  unlink(unlist(run$paths[c("location_effect", "pointwise")]))
  messages <- capture_messages(drawn <- draw_figures(open_run(run$folder)))
  expect_setequal(basename(drawn), c("trace.png", "predictive.png"))
  expect_match(messages, "california.png.*location_effect.csv", all = FALSE)
  expect_match(messages, "residuals.png.*pointwise.csv", all = FALSE)
})

test_that("a computer without a device for PNG files gives a message and no error", {
  run <- complete_run(us, "r01_pooled", withr::local_tempdir())
  local_mocked_bindings(png = function(...) stop("unable to start png() device"), .package = "grDevices")
  messages <- capture_messages(drawn <- draw_figures(run))
  expect_length(drawn, 0)
  expect_match(messages, "draw_figures", all = FALSE)
  expect_length(list.files(run$folder, pattern = "png$", recursive = TRUE), 0)
})
