# Run independently with Rscript scripts/02_normal_spectrum.R, from any working directory.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run using Rscript scripts/02_normal_spectrum.R")
root <- dirname(dirname(normalizePath(sub("^--file=", "", arg))))
setwd(root)
for (p in c("ggplot2", "patchwork")) if (!requireNamespace(p, quietly = TRUE))
  stop("Install the analysis package: ", p)

source("R/models_g_normal.R")
source("R/normal_ambiguity_functions.R")
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
settings <- list(t_min = -6, t_max = 6, n_t = 121L,
  var_lower = 0.5, var_upper = 1, classical_variance = 1,
  max_dx = 0.025, min_nodes = 128L, cfl = 0.9)
cache_file <- "results/normal_ambiguity.rds"
key <- list(settings = settings, source = unname(tools::md5sum(
  c("R/models_g_normal.R", "R/normal_ambiguity_functions.R", "scripts/02_normal_spectrum.R"))))
cache <- if (file.exists(cache_file)) readRDS(cache_file) else NULL

if (is.null(cache) || !identical(cache$key, key)) {
  result <- do.call(compute_normal_ambiguity, settings)
  normal_ambiguity_data <- result$data
  normal_ambiguity_checks <- validate_normal_ambiguity(normal_ambiguity_data)

  # Selected mesh refinements, preserving the existing notebook's resolution rule.
  # These differences are diagnostics, not certified error bounds.
  check_t <- unique(normal_ambiguity_data$t[
    unique(round(seq(1, settings$n_t, length.out = min(7, settings$n_t))))])
  normal_ambiguity_refinement <- do.call(rbind, lapply(c("cos", "sin"), function(probe) {
    message("Refining ", probe, " at selected frequencies...")
    fine <- g_normal_fourier(check_t, probe, settings$var_lower, settings$var_upper,
      max_dx = settings$max_dx / 2, min_nodes = 2 * settings$min_nodes, cfl = settings$cfl)
    coarse <- subset(normal_ambiguity_data, model == "G-normal" & test_function == probe)
    coarse <- coarse[match(check_t, coarse$t), ]
    data.frame(t = check_t, test_function = probe,
      lower_difference = fine$lower - coarse$lower,
      upper_difference = fine$upper - coarse$upper,
      amb_difference = fine$amb - coarse$amb)
  }))
  refinement_max <- max(abs(as.matrix(normal_ambiguity_refinement[3:5])))
  if (refinement_max > 1e-3)
    warning("Selected mesh refinement changes exceed 1e-3; inspect diagnostics before interpreting fine structure.")

  normal_ambiguity_metadata <- list(settings = result$settings,
    created = Sys.time(), solver = "R/models_g_normal.R:g_normal_expectation",
    solver_md5 = unname(tools::md5sum("R/models_g_normal.R")),
    computation_md5 = unname(tools::md5sum("R/normal_ambiguity_functions.R")),
    solver_diagnostics = result$solver_diagnostics, tolerance = 1e-10,
    refinement_max = refinement_max)

  cache <- list(key = key, data = normal_ambiguity_data,
    metadata = normal_ambiguity_metadata, refinement = normal_ambiguity_refinement)
  saveRDS(cache, cache_file)
}
normal_ambiguity_data <- cache$data

# Preserve the theoretical-model aesthetics of the original paper figures.
model_colors <- c("Classical" = "#444444", "M-normal" = "#AC522C",
                  "G-normal" = "#38816A")
model_types <- c("Classical" = "dotted", "M-normal" = "dashed",
                 "G-normal" = "dotdash")
model_shapes <- c("Classical" = 1, "M-normal" = 3, "G-normal" = 17)
model_labels <- c("Classical" = "Classical normal", "M-normal" = "M-normal",
                  "G-normal" = "G-normal")
model_order <- names(model_colors)

# Work on a local plotting copy. Saved bounds and amb are never changed.
one_sided_data <- normal_plot_data(subset(normal_ambiguity_data, t >= 0))
one_sided_data <- one_sided_data[one_sided_data$model %in% model_order, ]
classical_display_offset <- 0.015
one_sided_data$lower_display <- one_sided_data$lower -
  ifelse(one_sided_data$model == "Classical", classical_display_offset, 0)
frequency_limits <- c(0, max(one_sided_data$t))
column_labels <- ggplot2::as_labeller(c(cos = "E[cos(tX)]", sin = "E[sin(tX)]"))
frequency_axis <- function() ggplot2::scale_x_continuous(
  limits = frequency_limits, expand = ggplot2::expansion(mult = 0.015))

expectation_rows <- lapply(model_order, function(model_name) {
  d <- one_sided_data[one_sided_data$model == model_name, ]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = t)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
      fill = model_colors[[model_name]], alpha = 0.16) +
    ggplot2::geom_hline(yintercept = 0, colour = "#AAAAAA", linewidth = 0.25) +
    ggplot2::geom_line(ggplot2::aes(y = upper, linetype = "Upper"),
      colour = model_colors[[model_name]], linewidth = 0.65) +
    ggplot2::geom_line(ggplot2::aes(y = lower_display, linetype = "Lower"),
      colour = model_colors[[model_name]], linewidth = 0.65) +
    ggplot2::scale_linetype_manual(name = "Bound", breaks = c("Upper", "Lower"),
      values = c(Upper = "solid", Lower = "dashed")) +
    ggplot2::guides(linetype = ggplot2::guide_legend(
      override.aes = list(colour = "#444444"))) +
    ggplot2::facet_grid(. ~ test_function,
      labeller = ggplot2::labeller(test_function = column_labels)) +
    frequency_axis() +
    ggplot2::scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    ggplot2::labs(x = NULL, y = "Expectation", subtitle = model_labels[[model_name]]) +
    normal_plot_theme(11 - 1) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())
  if (model_name != model_order[1]) p <- p + ggplot2::theme(
    strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank())
  p
})

# Same marker cadence as the S&P 500 comparison: every tenth grid index.
frequency_grid <- sort(unique(one_sided_data$t))
marked_data <- one_sided_data[one_sided_data$t %in%
  frequency_grid[seq(1, length(frequency_grid), by = 10)], ]
ambiguity_row <- ggplot2::ggplot(one_sided_data,
    ggplot2::aes(t, amb, colour = model, linetype = model)) +
  ggplot2::geom_line(linewidth = 0.75) +
  ggplot2::geom_point(data = marked_data, ggplot2::aes(shape = model), size = 2) +
  ggplot2::facet_grid(. ~ test_function) +
  ggplot2::scale_colour_manual(name = "Model", values = model_colors,
    breaks = model_order, labels = model_labels) +
  ggplot2::scale_linetype_manual(name = "Model", values = model_types,
    breaks = model_order, labels = model_labels) +
  ggplot2::scale_shape_manual(name = "Model", values = model_shapes,
    breaks = model_order, labels = model_labels) +
  frequency_axis() +
  ggplot2::scale_y_continuous(limits = range(c(0, one_sided_data$amb, 0.01)),
    expand = ggplot2::expansion(mult = c(0.05, 0.06))) +
  ggplot2::labs(x = "Frequency t", y = "Ambiguity") +
  normal_plot_theme(11 - 1) +
  ggplot2::theme(strip.text = ggplot2::element_blank(),
                 strip.background = ggplot2::element_blank())

# One layout aligns both facet columns across the four equally tall data rows.
one_sided_strips <- patchwork::wrap_plots(
  c(list(patchwork::guide_area()), expectation_rows, list(ambiguity_row)),
  ncol = 1, heights = c(0.18, 1, 1, 1, 1), guides = "collect") &
  ggplot2::theme(legend.position = "top")

for (extension in c("pdf", "png")) {
  ggplot2::ggsave(
    file.path("figures", paste0("normal_expectation_strips.", extension)),
    one_sided_strips, width = 9, height = 10,
    units = "in", dpi = 180, bg = "white")
}
checks <- validate_normal_ambiguity(normal_ambiguity_data)
stopifnot(all(checks$passed))
saveRDS(list(settings = settings, checks = checks, refinement = cache$refinement,
  figures = "figures/normal_expectation_strips.png"), "results/normal_report.rds")
write.csv(checks, "results/normal_checks.csv", row.names = FALSE)
message("Normal spectrum complete: figures/normal_expectation_strips.{pdf,png}")
