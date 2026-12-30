# All figures. Each function returns a ggplot object and needs only the records of a run, never fit.rds.
#
#   run <- open_run("experiments/01_us_models/r06_hierarchical")
#   plot_state_map(run)
#   plot_residuals(run, open_run("experiments/01_us_models/r11_report_hierarchical"))   # side by side
#   plot_differences(read_record("experiments/01_us_models/comparison.json")$comparisons)
#   draw_figures(run)                       # all figures of a run, as PNG files in <run>/evaluation/
#   save_figure(plot_trace(run), "trace.png", width = 7, height = 5)
#
# Published rates are grey, corrected models blue, the report's settings orange. All colours can be told apart
# with a colour vision deficiency. The sizes are for half the width of a page.

INK <- "#191919"
OBSERVED <- "#bdbdbd"
RUN_COLOURS <- c("corrected model" = "#0072b2", "report's settings" = "#d55e00",
                 "prior of the model" = "#0072b2")
# below and above 0 on the maps, where the two colours of the runs would be misleading
LOW <- "#01665e"
MIDDLE <- "#f5f5f5"
HIGH <- "#8c510a"
NO_DATA <- "#b0b0b0"

figure_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(text = ggplot2::element_text(colour = INK),
                   axis.text = ggplot2::element_text(colour = "#555555"),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e4e4e4", linewidth = 0.3),
                   strip.text = ggplot2::element_text(colour = INK, hjust = 0),
                   legend.position = "top", legend.title = ggplot2::element_blank(),
                   legend.margin = ggplot2::margin(), plot.background = ggplot2::element_rect("white", NA),
                   plot.margin = ggplot2::margin(5, 12, 5, 5),   # room for half of the last number
                   plot.caption = ggplot2::element_text(colour = "#555555", hjust = 0),
                   plot.caption.position = "plot")
}

# "r07_hierarchical_zero_one" -> "hierarchical zero-one", "r08_report_pooled" -> "report's pooled"
run_name <- function(label) {
  name <- gsub("_", " ", sub("^r[0-9]{2}_", "", label))
  name <- sub("^report ", "report's ", sub("zero one", "zero-one", name))
  sub("gaussian", "Gaussian", name)
}

# One table for several runs: that of `read(run)` with the columns `panel`, the name of the run, and `kind`,
# one of the names of RUN_COLOURS
tables_of <- function(runs, read) {
  names <- vapply(runs, function(run) run_name(run$label), "")
  tables <- Map(function(run, name) {
    data.frame(read(run), panel = factor(name, levels = unique(names)),
               kind = names(RUN_COLOURS)[1 + isTRUE(run$info$report)])
  }, runs, names)
  do.call(rbind, unname(tables))
}

# A panel for each run, or no panels if there is only one
panels_of <- function(runs) if (length(runs) > 1) ggplot2::facet_wrap(~panel, nrow = 1)

percent <- function(x) paste(100 * x, "%")
# The probability of all intervals in the figures but those of the planned comparisons, which have their own
figure_interval <- function() read_settings("evaluation")$interval
interval_name <- function() paste(percent(figure_interval()), "interval")

#' The `comparisons` of comparison.json: the difference of the scores with its interval, those that decide on
#' the statement above the others, and those that were added later below all planned ones.
plot_differences <- function(comparisons) {
  pair <- sprintf("%s \u2212 %s (%s %%)", run_name(comparisons$better), run_name(comparisons$than),
                  100 * comparisons$interval)
  groups <- c("decides on the statement", "other questions", "added later")
  group <- ifelse(!comparisons$planned, 3, ifelse(comparisons$decides, 1, 2))
  data <- data.frame(comparisons, pair = factor(pair, levels = rev(pair)),
                     group = factor(groups[group], levels = groups),
                     result = comparison_result(comparisons))
  blue <- RUN_COLOURS[[1]]
  ggplot2::ggplot(data, ggplot2::aes(.data$difference, .data$pair)) +
    ggplot2::geom_vline(xintercept = 0, colour = INK, linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$low, xmax = .data$high), orientation = "y", width = 0,
                           colour = blue, linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$result, fill = .data$result), colour = blue, size = 2.4,
                        stroke = 0.8, show.legend = TRUE) +
    # filled triangles that point up and down, a hollow circle and a cross
    ggplot2::scale_shape_manual(values = setNames(c(24, 25, 21, 4), RESULTS), drop = FALSE) +
    ggplot2::scale_fill_manual(values = setNames(c(blue, blue, "white", "white"), RESULTS), drop = FALSE) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$group), scales = "free_y", space = "free_y",
                        labeller = ggplot2::label_wrap_gen(12)) +
    ggplot2::labs(y = NULL, x = paste0("Difference of the scores with its interval\n",
                                       "(above 0: the first model predicts better)")) +
    figure_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), legend.location = "plot",
                   strip.text.y = ggplot2::element_text(angle = 0), panel.spacing.y = ggplot2::unit(10, "pt"))
}

# The scores that decide: those of the cross-validation if the run has them
deciding_scores <- function(run) {
  read.csv(if (is.null(run$metrics_kfold)) run$paths$pointwise else run$paths$pointwise_kfold)
}

# The mean residual in ten groups of equal size, in the order of the predicted rate: `predicted`, `residual`
# and the ends `low` and `high` of the interval of the mean
residual_means <- function(scores) {
  scores <- scores[order(scores$predicted), ]
  residual <- scores$rate - scores$predicted
  group <- ceiling(10 * seq_along(residual) / length(residual))
  mean_of <- function(x) as.numeric(tapply(x, group, mean))
  se <- as.numeric(tapply(residual, group, function(x) sd(x) / sqrt(length(x))))
  ends <- mean_of(residual) + outer(se, qnorm(interval_ends(figure_interval())))
  data.frame(predicted = mean_of(scores$predicted), residual = mean_of(residual), low = ends[, 1],
             high = ends[, 2])
}

#' Published minus predicted rate of each community, over the rate that is predicted for it when it is left
#' out, with the means of ten groups: they show in which range a model is off. One panel for each of the
#' evaluated runs `...`. Not over the published rate: there the residuals of a perfect model rise, too,
#' because the published rate is on both axes (see evaluation/residual_slope.json).
plot_residuals <- function(...) {
  runs <- list(...)
  means <- tables_of(runs, function(run) residual_means(deciding_scores(run)))
  ggplot2::ggplot(tables_of(runs, deciding_scores), ggplot2::aes(.data$predicted)) +
    ggplot2::geom_hline(yintercept = 0, colour = INK, linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(y = .data$rate - .data$predicted, colour = .data$kind), size = 0.9,
                        alpha = 0.35, stroke = 0, shape = 16, show.legend = FALSE) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$low, ymax = .data$high), means, colour = INK) +
    ggplot2::geom_point(ggplot2::aes(y = .data$residual), means, colour = INK, size = 1.3) +
    ggplot2::scale_colour_manual(values = RUN_COLOURS) +
    ggplot2::labs(x = "Predicted crime rate", y = "Published \u2212 predicted rate",
                  caption = paste("Black: mean of each tenth of the communities,", interval_name())) +
    panels_of(runs) + figure_theme()
}

# Grey bars for the published rates, points with intervals for the shares of a model: tables of share_table()
draw_shares <- function(data) {
  bars <- "published rates"
  ggplot2::ggplot(data) +
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$from, xmax = .data$to, ymin = 0, ymax = .data$observed,
                                    fill = bars), colour = "white", linewidth = 0.3) +
    ggplot2::geom_linerange(ggplot2::aes((.data$from + .data$to) / 2, ymin = .data$lower, ymax = .data$upper,
                                         colour = .data$kind), linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes((.data$from + .data$to) / 2, .data$predicted, colour = .data$kind),
                        size = 1.3) +
    ggplot2::scale_fill_manual(values = setNames(OBSERVED, bars)) +
    ggplot2::scale_colour_manual(values = RUN_COLOURS,
                                 labels = function(kind) paste0(kind, ", ", interval_name())) +
    ggplot2::guides(fill = ggplot2::guide_legend(order = 1), colour = ggplot2::guide_legend(order = 2)) +
    ggplot2::scale_x_continuous(breaks = (0:5) / 5, labels = as.character) +
    ggplot2::scale_y_continuous(labels = percent, expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Rate, in steps of 0.05", y = "Share of the communities") +
    figure_theme() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

#' The share of the communities in each 0.05 of the rate: published, and in data sets that the fitted model
#' generates, with its interval. One panel for each of the runs `...`, which describe_run() has seen.
plot_predictive <- function(...) {
  runs <- list(...)
  draw_shares(tables_of(runs, function(run) read.csv(run$paths$predictive))) + panels_of(runs)
}

#' The same for data sets that come from the priors alone. `simulated` is a list with a matrix of rates for
#' each model, data sets x communities, under the label of the run; `published` are the published rates.
plot_prior_predictive <- function(simulated, published) {
  panels <- run_name(names(simulated))
  data <- do.call(rbind, Map(function(rates, panel) {
    data.frame(share_table(published, bin_counts(rates), figure_interval()),
               panel = factor(panel, levels = panels), kind = "prior of the model")
  }, unname(simulated), panels))
  draw_shares(data) +
    ggplot2::facet_wrap(~panel, ncol = if (length(simulated) > 4) 4 else length(simulated))
}

# A name of brms in words, for the parameters that plot_trace() shows by itself; others stay as they are.
# "Intercept" of brms is the one for centred predictors, b_Intercept the one of the formula.
parameter_name <- function(name) {
  name <- sub("^Intercept", "Intercept, predictors centred", name)
  name <- sub("centred_(phi|zoi|coi)$", "centred (\\1)", name)
  name <- sub("^b_(phi|zoi|coi)_(.*)$", "\\2 (\\1)", name)
  name <- sub("^b_", "", name)
  name <- sub("^phi$", "precision", name)
  name <- sub("^sd_state__(.*)$", "SD of states: \\1", name)
  name <- sub("^r_state\\[(\\d+),(.*)\\]$", "state \\1: \\2", name)
  name <- sub("^cor_state__(.*)__(.*)$", "correlation: \\1, \\2", name)
  name <- sub("^sds_s([a-z]+).*$", "SD of the spline: \\1", name)
  name <- sub("^s_s([a-z]+).*(\\[\\d+\\])$", "spline: \\1 \\2", name)
  name <- sub("^sdgp_.*$", "SD of the process", name)
  name <- sub("^lscale_gpeastnorth$", "length scale (100 km)", name)
  sub("^lscale_.*$", "length scale", name)   # of the report: in units of its scaled axes
}

#' The kept draws of every chain, one panel per parameter: the coefficients of the mean, the precision, the
#' spreads and the length scale, and whichever parameters have the worst Rhat and ESS, as far as draws.rds has
#' them.
plot_trace <- function(run) {
  draws <- readRDS(run$paths$draws)
  usual <- grep("^(b_|phi$|sd_|sds_|sdgp_|lscale_)", names(draws), value = TRUE)
  usual <- grep("^b_(phi|zoi|coi)_", usual, value = TRUE, invert = TRUE)
  worst <- unlist(run$diagnostics[c("worst_rhat", "worst_bulk_ess", "worst_tail_ess")])
  parameters <- union(usual, intersect(worst, names(draws)))
  data <- do.call(rbind, lapply(parameters, function(name) {
    data.frame(chain = factor(draws$chain), iteration = draws$iteration, value = draws[[name]],
               parameter = factor(parameter_name(name), levels = parameter_name(parameters)))
  }))
  ggplot2::ggplot(data, ggplot2::aes(.data$iteration, .data$value, colour = .data$chain)) +
    ggplot2::geom_line(linewidth = 0.25) +
    ggplot2::scale_colour_viridis_d(end = 0.85, name = "chain") +
    ggplot2::facet_wrap(~parameter, scales = "free_y", ncol = 3) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 1))) +
    ggplot2::labs(x = "Iteration after warm-up", y = NULL) +
    figure_theme() +
    ggplot2::theme(legend.title = ggplot2::element_text(), strip.text = ggplot2::element_text(size = 9),
                   strip.clip = "off")
}

# The posterior mean of the effect of each state on the logit of the mean, for a community with the average
# predictors of the US. Not the varying intercept alone: that is the effect where all predictors are 0, which
# is at the edge of the data and depends on the slopes.
state_effects <- function(run) {
  if (!run$model$state_effects) stop(run$label, " has no state effects")
  us <- load_data("us")
  community <- c(Intercept = 1, colMeans(us[predictor_set(us, run$model$predictors)]))
  draws <- readRDS(run$paths$draws)
  states <- sort(unique(us$state))
  effect <- vapply(states, function(state) {
    mean(as.matrix(draws[sprintf("r_state[%d,%s]", state, names(community))]) %*% community)
  }, 1)
  data.frame(state = states, effect = effect)
}

# Colours for effects on the logit scale: 0 is light, and both directions go equally far, at most to 1. Larger
# effects have the colour of 1: a single community with 4 would make all others pale.
effect_colours <- function(effects, title) {
  largest <- max(abs(effects))
  end <- min(largest, 1)
  ggplot2::scale_fill_gradient2(
    title, low = LOW, mid = MIDDLE, high = HIGH, na.value = NO_DATA, limits = c(-end, end),
    oob = function(x, range) pmin(pmax(x, range[1]), range[2]),
    breaks = if (largest > 1) c(-1, -0.5, 0, 0.5, 1) else ggplot2::waiver(),
    labels = if (largest > 1) c("\u2264 \u22121", "\u22120.5", "0", "0.5", "\u2265 1") else ggplot2::waiver())
}
map_theme <- function() {
  figure_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_blank(), legend.position = "bottom",
                   legend.title = ggplot2::element_text(size = 10),
                   legend.key.height = ggplot2::unit(8, "pt"))
}

#' The effect of each state in a hierarchical model, on the map of the 48 states: the posterior mean on the
#' logit scale, for a community with average predictors. States without a community are grey.
plot_state_map <- function(run) {
  effects <- state_effects(run)
  codes <- maps::state.fips
  # "michigan:north" and "michigan:south" are one state
  codes <- unique(data.frame(state = codes$fips, region = sub(":.*$", "", codes$polyname)))
  outline <- ggplot2::map_data("state")
  outline$effect <- effects$effect[match(codes$state[match(outline$region, codes$region)], effects$state)]
  us <- load_data("us")
  # Alaska and Hawaii; the second one has no community in the data
  not_drawn <- if (2 %in% us$state) paste0(" Not drawn: Alaska (", sum(us$state == 2), " communities).")
  ggplot2::ggplot(outline, ggplot2::aes(.data$long, .data$lat, group = .data$group, fill = .data$effect)) +
    ggplot2::geom_polygon(colour = "#888888", linewidth = 0.2) +
    ggplot2::coord_quickmap() +
    effect_colours(effects$effect, "Effect of the state\non the logit") +
    ggplot2::labs(caption = paste0("Grey: no community in the data.", not_drawn)) +
    map_theme()
}

# The two parts of the map of California in degrees, with the same ratio of height to width in kilometres. In
# the second one the points of the first are too close to each other.
MAP_AREAS <- list("California" = list(long = c(-124.7, -113.9), lat = c(32.3, 42.2)),
                  "around Los Angeles" = list(long = c(-118.75, -117.55), lat = c(33.38, 34.42)))
MAP_RATIO <- 1.15

inside_area <- function(area, long, lat) {
  long >= area$long[1] & long <= area$long[2] & lat >= area$lat[1] & lat <= area$lat[2]
}

# The outline of California as a path that ends at the border of the area
california_outline <- function(area) {
  outline <- ggplot2::map_data("state", "california")
  # more points between those of the map, so that the path ends close to the border
  finer <- function(x) approx(x, n = 10 * length(x))$y
  long <- finer(outline$long)
  lat <- finer(outline$lat)
  outside <- !inside_area(area, long, lat)
  data.frame(long = replace(long, outside, NA), lat = replace(lat, outside, NA))
}

#' The effect of the location on the logit of the mean, for every community of California at its position:
#' above for the whole state, below for the surroundings of Los Angeles, where the points of the first map
#' hide each other. One column for each of the runs `...`, which have a location and which describe_run() has
#' seen. The positions are the corrected ones, also for the report's runs, which had six of them wrong, and
#' for shuffled positions, where the effect belongs to the position that the model was given instead.
plot_california <- function(...) {
  runs <- list(...)
  table <- load_data("california")
  effects <- tables_of(runs, function(run) {
    effect <- read.csv(run$paths$location_effect)
    if (!identical(effect$community, table$community)) stop(run$label, " has other communities than the data")
    data.frame(long = table$longitude, lat = table$latitude, effect = effect$mean)
  })
  panel_names <- outer(levels(effects$panel), names(MAP_AREAS), if (length(runs) > 1) {
    function(run, area) paste(run, area, sep = ", ")
  } else {
    function(run, area) area
  })
  # the parts of a figure for each area and run, as one table with the panel where they belong
  everywhere <- function(make) {
    parts <- list()
    for (i in seq_along(MAP_AREAS)) {
      for (j in seq_along(runs)) {
        part <- make(MAP_AREAS[[i]], effects[effects$panel == levels(effects$panel)[j], ])
        parts <- c(parts, list(data.frame(part, where = factor(panel_names[j, i], levels = panel_names))))
      }
    }
    do.call(rbind, parts)
  }
  outline <- everywhere(function(area, points) california_outline(area))
  points <- everywhere(function(area, points) points[inside_area(area, points$long, points$lat), ])
  corners <- everywhere(function(area, points) as.data.frame(area))
  ggplot2::ggplot(points, ggplot2::aes(.data$long, .data$lat)) +
    ggplot2::geom_path(data = outline, colour = "#888888", linewidth = 0.3, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$effect), shape = 21, size = 1.7, stroke = 0.2,
                        colour = INK) +
    ggplot2::geom_blank(data = corners) +
    ggplot2::facet_wrap(~where, ncol = length(runs), scales = "free") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) + ggplot2::scale_y_continuous(expand = c(0, 0)) +
    effect_colours(effects$effect, "Effect of the location\non the logit") +
    map_theme() +
    ggplot2::theme(aspect.ratio = MAP_RATIO,
                   panel.border = ggplot2::element_rect(colour = "#cccccc", fill = NA, linewidth = 0.3))
}

# Can this R write PNG files with text? On a node of a cluster a library or the fonts can be missing.
png_works <- function() {
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  problem <- function(condition) FALSE
  tryCatch({
    grDevices::png(file, type = "cairo")
    tryCatch({
      graphics::plot.new()
      graphics::text(0.5, 0.5, "a")
      TRUE
    }, finally = grDevices::dev.off())
  }, error = problem, warning = problem)
}

# Write a figure as a PNG file; width and height in inches, `...` for grDevices::png(). Returns the path, or
# nothing with a message if this computer cannot draw.
save_figure <- function(plot, path, width = 5, height = 3.5, dpi = 200, ...) {
  if (!png_works()) {
    message("no figure ", path, ": R cannot write PNG files here. It can be drawn on another computer from ",
            "the records; for a run folder with draw_figures(open_run(folder))")
    return(character())
  }
  ggplot2::ggsave(path, plot, width = width, height = height, dpi = dpi, device = grDevices::png,
                  type = "cairo", ...)
  path
}

#' Draw all figures of a run from its records into <run>/evaluation/: trace.png, predictive.png,
#' residuals.png, for a model with state effects state_map.png and for one with a location california.png. A
#' figure whose record is missing is left out with a message. Needs no fit.rds. Returns the paths.
draw_figures <- function(run) {
  if (!is_fitted(run)) stop(run$label, " is not fitted in ", run$folder)
  dir.create(file.path(run$folder, "evaluation"), showWarnings = FALSE)
  # `plot` is evaluated only when it is used, so not before the record is known to be there
  draw <- function(name, needs, plot, ...) {
    if (!file.exists(run$paths[[needs]])) {
      message(run$label, ": no ", name, ", because there is no ", RUN_FILES[[needs]])
      return(character())
    }
    save_figure(plot, file.path(run$folder, "evaluation", name), ...)
  }
  scores <- if (is.null(run$metrics_kfold)) "pointwise" else "pointwise_kfold"
  # thousands of crossing lines with soft edges would make a file five times as large
  drawn <- c(draw("trace.png", "draws", plot_trace(run), width = 7, height = 6, dpi = 120,
                  antialias = "none"),
             draw("predictive.png", "predictive", plot_predictive(run)),
             draw("residuals.png", scores, plot_residuals(run)),
             if (run$model$state_effects) draw("state_map.png", "draws", plot_state_map(run)),
             if (run$model$location != "none") {
               draw("california.png", "location_effect", plot_california(run), width = 3, height = 6.5)
             })
  invisible(drawn)
}
