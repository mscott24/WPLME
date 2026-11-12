# make_figures.R
# Author: Matthew R. Scott
#
# Manuscript figures for the Wiener process mixed-effects model simulation.
#
# To run:
#   source("make_figures.R")
#   make_simulation_figures("simulation_results")

manuscript_scenarios <- function() {
  data.frame(
    scenario = 1:8,
    label = c("Large, long", "Moderate, long", "Moderate, short",
              "Small, short", "Irregular visits", "Higher diffusion",
              "Higher slope variance", "Null diffusion treatment"),
    stringsAsFactors = FALSE
  )
}

prepare_manuscript_data <- function(d) {
  # Earlier results used different scenario numbers; match both the ID and label.
  if ("label" %in% names(d)) {
    legacy_labels <- c("Larger trial", "Longer trial", "Shorter trial",
                       "Smaller sample", "Irregular visits", "Higher diffusion",
                       "Higher slope variance", "No diffusion effect",
                       "LME-generated data", "RI + Wiener-generated data")
    legacy <- match(paste(d$scenario, d$label), paste(c(10, 1:9), legacy_labels))
    d$scenario[!is.na(legacy)] <- legacy[!is.na(legacy)]
  }
  key <- manuscript_scenarios()
  d <- d[d$scenario %in% key$scenario, , drop = FALSE]
  d$display_label <- sprintf("%s (S%s)", key$label[match(d$scenario, key$scenario)], d$scenario)
  d$model <- as.character(d$model)
  d$model[d$model == "LMM"] <- "LME" # also accept either data spelling
  if (any(!d$model %in% c("WP", "LME")))
    stop("Unexpected model value in the input CSV.")
  d$method <- factor(ifelse(d$model == "WP", "WP model", "LMM"),
                     levels = c("WP model", "LMM"))
  d
}

manuscript_theme <- function(show_legend = FALSE, show_strips = TRUE) {
  p <- ggplot2::theme_bw(base_size = 13, base_family = "sans") +
    ggplot2::theme(
      text = ggplot2::element_text(color = "black"),
      panel.border = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      panel.spacing.x = grid::unit(0.60, "cm"),
      axis.line.x = ggplot2::element_line(color = "black", linewidth = 0.3),
      axis.ticks.x = ggplot2::element_line(color = "black", linewidth = 0.3),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(color = "black", size = 11.5),
      axis.text.y = ggplot2::element_text(
        color = "black", size = 12, margin = ggplot2::margin(r = 5)),
      axis.title.x = ggplot2::element_text(
        face = "bold", size = 13, margin = ggplot2::margin(t = 4)),
      axis.title.y = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(
        color = "black", size = 15, margin = ggplot2::margin(t = 1, b = 5)),
      legend.position = if (show_legend) "top" else "none",
      legend.justification = "center",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 13),
      legend.key.height = grid::unit(0.40, "cm"),
      legend.margin = ggplot2::margin(t = 0, r = 0, b = 2, l = 0),
      legend.box.spacing = grid::unit(0.06, "in"),
      plot.margin = ggplot2::margin(t = 3, r = 10, b = 3, l = 4)
    )
  if (!show_strips) p <- p +
      ggplot2::theme(strip.text.x = ggplot2::element_blank(),
                     strip.background = ggplot2::element_blank())
  p
}

axis_range <- function(d, metric, terms, default_range, padding = 0) {
  x <- d[d$term %in% terms, metric]
  x <- x[is.finite(x)]
  if (!length(x)) return(default_range)
  c(min(default_range[1], min(x) - padding),
    max(default_range[2], max(x) + padding))
}

padded_axis_range <- function(x_range, fraction = 0.035) {
  x_range + c(-1, 1) * diff(x_range) * fraction
}

manuscript_metric_plot <- function(d, metric, terms, parameter_labels,
                                  x_title, x_range, x_breaks, reference,
                                  band = NULL, show_legend = FALSE,
                                  show_strips = TRUE, tick_digits = NULL,
                                  offset = 0.12) {
  key <- manuscript_scenarios()
  z <- d[d$term %in% terms & is.finite(d[[metric]]), , drop = FALSE]
  z$term <- factor(z$term, levels = terms)
  z$value <- z[[metric]]
  # Simulation 1 at the top.
  z$y <- nrow(key) + 1 - z$scenario +
    ifelse(z$model == "WP", offset, -offset)
  # If the term has no usable estimates, still render its reference panel...
  y_labels <- rev(paste0(key$label, " (S", key$scenario, ")"))
  p <- ggplot2::ggplot(z, ggplot2::aes(x = value, y = y,
                                       color = method, shape = method))
  if (!is.null(band)) p <- p +
    ggplot2::annotate("rect", xmin = band[1], xmax = band[2],
                      ymin = -Inf, ymax = Inf, fill = "#F0F5F1")
  p +
    ggplot2::geom_vline(xintercept = reference, linetype = "dashed",
                        color = "grey45", linewidth = 0.4) +
    ggplot2::geom_point(size = 2.6, na.rm = TRUE, show.legend = TRUE) +
    ggplot2::scale_color_manual(
      values = c("WP model" = "#1D7188", "LMM" = "#C43A2E"),
      limits = c("WP model", "LMM"), drop = FALSE) +
    ggplot2::scale_shape_manual(
      values = c("WP model" = 16, "LMM" = 17),
      limits = c("WP model", "LMM"), drop = FALSE) +
    ggplot2::scale_y_continuous(
      breaks = seq_len(nrow(key)), labels = y_labels,
      limits = c(0.5, nrow(key) + 0.5), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = if (is.null(tick_digits)) ggplot2::waiver() else
        function(x) sprintf(paste0("%.", tick_digits, "f"), x),
      guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::coord_cartesian(
      xlim = padded_axis_range(x_range), expand = FALSE) +
    ggplot2::facet_wrap(
      ~ term, nrow = 1, drop = FALSE,
      labeller = ggplot2::as_labeller(parameter_labels, ggplot2::label_parsed)) +
    ggplot2::labs(x = x_title, y = NULL, color = NULL, shape = NULL) +
    manuscript_theme(show_legend, show_strips)
}

save_manuscript_plot <- function(p, output_dir, stem, width, height) {
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(
      file.path(output_dir, paste0(stem, ".", ext)), plot = p,
      width = width, height = height, units = "in", dpi = 300,
      bg = "white", limitsize = FALSE
    )
  }
}

make_estimation_figure <- function(d, terms, titles, variance = FALSE) {
  if (variance) {
    bias_range <- axis_range(d, "standardized_bias", terms, c(-0.5, 15.5), 0.2)
    cp_range <- c(0, 1)
    bias_breaks <- if (bias_range[2] <= 15.5 && bias_range[1] >= -0.5)
      c(0, 5, 10, 15) else pretty(bias_range, n = 5)
    cp_breaks <- seq(0, 1, by = 0.25)
  } else {
    bias_range <- axis_range(d, "standardized_bias", terms, c(-0.5, 0.5), 0.03)
    cp_range <- axis_range(d, "coverage", terms, c(0.90, 1.00), 0.005)
    cp_range[1] <- max(0, cp_range[1])
    cp_range[2] <- min(1, cp_range[2])
    bias_breaks <- if (bias_range[1] >= -0.5 && bias_range[2] <= 0.5)
      seq(-0.4, 0.4, by = 0.2) else pretty(bias_range, n = 5)
    cp_breaks <- if (cp_range[1] >= 0.90) seq(0.90, 1.00, by = 0.02)
    else pretty(cp_range, n = 5)
  }
  parameter_labels <- stats::setNames(
    vapply(titles, function(x) paste(as.character(x), collapse = ""), character(1)),
    terms
  )
  top <- manuscript_metric_plot(
    d, "standardized_bias", terms, parameter_labels,
    "Standardized bias", bias_range, bias_breaks,
    band = c(-0.40, 0.40), reference = 0,
    show_legend = TRUE, show_strips = TRUE
  )
  bottom <- manuscript_metric_plot(
    d, "coverage", terms, parameter_labels,
    "Coverage probability", cp_range, cp_breaks,
    band = c(0.93, 0.97), reference = 0.95,
    show_legend = FALSE, show_strips = FALSE, tick_digits = 2
  )
  # Keep the top legend inside its faceted row, above the parameter labels.
  # Patchwork aligns the two rows; every facet has the same physical width.
  patchwork::wrap_plots(top, bottom, ncol = 1,
                        heights = c(1, 1), guides = "keep")
}

prepare_testing_data <- function(tests) {
  tests$raw_scenario <- tests$scenario
  tests <- prepare_manuscript_data(
    tests[tests$term %in% c("beta_3", "eta_1"), , drop = FALSE]
  )
  power <- tests[
    tests$condition == "main" & is.finite(tests$power),
    , drop = FALSE
  ]
  power$analysis <- rep("Power", nrow(power))
  power$rate <- power$power

  # S8 already has eta_1 = 0 in the main data-generating model.
  use_null <- (
    tests$term == "beta_3" & tests$condition == "mean_null"
  ) | (
    tests$term == "eta_1" & tests$condition == "diffusion_null"
  ) | (
    tests$term == "eta_1" & tests$scenario == 8 & tests$condition == "main"
  )
  type1 <- tests[use_null & is.finite(tests$type1_error), , drop = FALSE]
  type1$analysis <- rep("Type I error", nrow(type1))
  type1$rate <- type1$type1_error

  d <- rbind(power, type1)
  if (!nrow(d)) {
    stop("No valid beta_3 / eta_1 power or Type I error results in tests.csv.")
  }
  d$mcse <- d$mcse_rejection
  d <- d[
    order(
      d$scenario,
      match(d$analysis, c("Power", "Type I error")),
      match(d$term, c("beta_3", "eta_1")),
      match(d$model, c("WP", "LME"))
    ), , drop = FALSE
  ]
  rownames(d) <- NULL
  d
}

make_simulation_power_type1 <- function(
    input_dir = "simulation_results",
    output_dir = file.path(input_dir, "figures"),
    alpha = NULL) {
  for (package in c("ggplot2", "patchwork")) {
    if (!requireNamespace(package, quietly = TRUE))
      stop("Install required package: ", package, call. = FALSE)
  }

  path <- file.path(input_dir, "tests.csv")
  if (!file.exists(path))
    stop("Missing ", path, ". Run run_simulations.R first.")

  tests <- read.csv(path, stringsAsFactors = FALSE)
  needed <- c(
    "scenario", "condition", "model", "term", "power",
    "type1_error", "n_test", "mcse_rejection", "alpha"
  )
  if (!all(needed %in% names(tests))) {
    stop("tests.csv is missing: ",
         paste(setdiff(needed, names(tests)), collapse = ", "))
  }

  saved_alpha <- unique(tests$alpha[is.finite(tests$alpha)])
  if (is.null(alpha)) alpha <- saved_alpha
  if (length(alpha) != 1 || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number between zero and one.")
  }
  if (length(saved_alpha) != 1 ||
      !isTRUE(all.equal(alpha, saved_alpha))) {
    stop("alpha must match tests.csv.")
  }

  d <- prepare_testing_data(tests)
  if (!any(d$analysis == "Type I error")) {
    warning("No null-condition results: use run_simulations(..., run_null = TRUE).")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  result <- d[, c(
    "scenario", "display_label", "raw_scenario", "condition", "model", "term",
    "analysis", "n_test", "rate", "mcse"
  )]
  names(result) <- c(
    "simulation", "simulation_label", "raw_scenario", "condition", "model", "term",
    "analysis", "n_test", "estimate", "mcse"
  )
  write.csv(
    result, file.path(output_dir, "power_type1_summary.csv"),
    row.names = FALSE
  )

  terms <- c("beta_3", "eta_1")
  parameter_labels <- c(beta_3 = "beta[3]", eta_1 = "eta[1]")
  power <- manuscript_metric_plot(
    d[d$analysis == "Power", , drop = FALSE], "rate", terms, parameter_labels,
    "Power", c(0, 1), seq(0, 1, by = 0.2), reference = 0.80,
    show_legend = TRUE, show_strips = TRUE, tick_digits = 1, offset = 0.10
  )

  null_values <- d$rate[d$analysis == "Type I error"]
  max_rate <- if (length(null_values)) max(null_values) else 0
  axis_top <- max(0.10, alpha * 2, max_rate + 0.01)
  if (axis_top <= 0.10 + 1e-10) {
    type1_breaks <- seq(0, 0.1, by = 0.02)
  } else {
    type1_breaks <- pretty(c(0, axis_top), n = 6)
    type1_breaks <- type1_breaks[
      type1_breaks >= 0 & type1_breaks <= axis_top
    ]
  }
  type1 <- manuscript_metric_plot(
    d[d$analysis == "Type I error", , drop = FALSE], "rate", terms, parameter_labels,
    "Type I error", c(0, axis_top), type1_breaks, reference = alpha,
    show_legend = FALSE, show_strips = FALSE, tick_digits = 2, offset = 0.10
  )

  p <- patchwork::wrap_plots(
    power, type1, ncol = 1, heights = c(1, 1), guides = "keep"
  )
  save_manuscript_plot(p, output_dir, "figure_power_type1", 8, 5.6)
  message("Power / Type I error figure and table saved in ", normalizePath(output_dir))
  invisible(list(plot = p, summary = result))
}

make_simulation_figures <- function(
    input_dir = "simulation_results",
    output_dir = file.path(input_dir, "figures"),
    alpha = NULL) {
  for (package in c("ggplot2", "patchwork")) {
    if (!requireNamespace(package, quietly = TRUE))
      stop("Install required package: ", package, call. = FALSE)
  }
  path <- file.path(input_dir, "performance.csv")
  if (!file.exists(path)) stop("Missing ", path, ". Run run_simulations.R first.")
  performance <- read.csv(path, stringsAsFactors = FALSE)
  needed <- c("scenario", "condition", "model", "term", "standardized_bias", "coverage")
  if (!all(needed %in% names(performance)))
    stop("performance.csv is missing: ", paste(setdiff(needed, names(performance)), collapse = ", "))
  performance <- prepare_manuscript_data(
    performance[performance$condition == "main", , drop = FALSE]
  )
  if (!nrow(performance)) stop("No main-condition data for scenarios 1:8.")
  missing <- setdiff(manuscript_scenarios()$scenario, unique(performance$scenario))
  if (length(missing))
    warning("No main-condition data for scenario(s): ", paste(missing, collapse = ", "))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  fixed <- make_estimation_figure(
    performance, terms = c("beta_3", "eta_0", "eta_1"),
    titles = list(expression(beta[3]), expression(eta[0]), expression(eta[1]))
  )
  variances <- make_estimation_figure(
    performance, terms = c("psi_00", "psi_10", "psi_11", "sigma_sq_ep"),
    titles = list(expression(psi["00"]), expression(psi["01"]),
                  expression(psi["11"]), expression(sigma[epsilon]^2)),
    variance = TRUE
  )
  
  save_manuscript_plot(fixed, output_dir, "figure3_fixed_diffusion", 13, 5.6)
  save_manuscript_plot(variances, output_dir, "figure4_variances", 13, 5.6)
  message("Estimation figures saved in ", normalizePath(output_dir))

  tests_path <- file.path(input_dir, "tests.csv")
  power_type1 <- NULL
  if (file.exists(tests_path)) {
    power_type1 <- make_simulation_power_type1(input_dir, output_dir, alpha)
  } else {
    warning("Missing ", tests_path, ". Power and Type I error figure skipped.")
  }
  invisible(list(fixed_diffusion = fixed, variances = variances,
                 power_type1 = power_type1))
}

if (sys.nframe() == 0L) make_simulation_figures()
