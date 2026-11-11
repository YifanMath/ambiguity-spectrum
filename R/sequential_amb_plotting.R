if (!require(ggplot2, quietly = TRUE))
  stop("Install the required package: ggplot2")

# Plotting only; callers provide the saved result, never the solver.
plot_sequential_amb <- function(result) {
  d <- result$summary
  levels <- c("empirical_sp500", "classical_normal", "m_normal", "g_normal")
  labels <- c("S&P 500 windows", "Classical normal", "M-normal", "G-normal")
  d$model <- factor(d$model, levels, labels)
  d$test_function <- factor(d$test_function, c("cos", "sin"),
                            c("Cosine ambiguity", "Sine ambiguity"))
  marks <- d[d$t %in% result$config$t[seq(1, length(result$config$t), by = 10)], ]
  ggplot(d, aes(t, amb, colour = model, linetype = model)) +
    geom_line(linewidth = 0.75) +
    geom_point(data = marks, aes(shape = model), size = 2) +
    facet_wrap(~test_function, nrow = 1) +
    scale_colour_manual(values = c("#185F8D", "#444444", "#AC522C", "#38816A")) +
    scale_linetype_manual(values = c("solid", "dotted", "dashed", "dotdash")) +
    scale_shape_manual(values = c(16, 1, 3, 17)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.06))) +
    labs(x = "Frequency t (inverse percentage-point units)", y = "Ambiguity",
      caption = paste(if (result$config$preprocessing == "ar1") "AR(1) residuals of 100 x log returns."
                      else "Centered 100 x log returns.",
                      "Classical and M-normal sine curves coincide at zero.")) +
    normal_plot_theme() + theme(legend.position = "bottom")
}

