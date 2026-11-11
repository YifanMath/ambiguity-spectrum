if (!require(ggplot2, quietly = TRUE))
  stop("Install the required package: ggplot2")

# Source this file to define Dirac settings and helpers without generating figures.

# Editable frequency ranges for the three Dirac figure exports.
# Each range uses n_t equally spaced points, including both endpoints.
dirac_frequency_settings <- list(
  t_min = 0,
  t_max = 20,           # Original four-panel figure and full-range overlay.
  short_t_max = 4*pi,   # About 12.57: two periods for the default support pairs.
  n_t = 2001
)

dirac_configurations <- function() {
  data.frame(configuration = c("A", "B"), a = c(-1, -0.5), b = c(2, 2.5))
}

dirac_common_zeros <- function(t, r) {
  first <- ceiling(min(t)*r/pi)
  last <- floor(max(t)*r/pi)
  if (first > last) return(numeric())
  seq(first, last)*pi/r
}

compute_dirac_ambiguity_spectrum <- function(
    configurations = dirac_configurations(),
    t = with(dirac_frequency_settings, seq(t_min, t_max, length.out = n_t))) {
  if (!is.data.frame(configurations) || !nrow(configurations) ||
      !all(c("configuration", "a", "b") %in% names(configurations)))
    stop("configurations must contain rows with configuration, a, and b.")
  if (anyNA(configurations$configuration) ||
      anyDuplicated(as.character(configurations$configuration)))
    stop("Configuration names must be nonmissing and unique.")
  real_finite <- function(x) is.numeric(x) && !is.complex(x) && all(is.finite(x))
  if (!real_finite(configurations$a) || !real_finite(configurations$b) ||
      any(configurations$a >= configurations$b))
    stop("Each support pair must satisfy finite real a < b.")
  if (!length(t) || !real_finite(t) || anyDuplicated(t))
    stop("t must be a nonempty vector of distinct finite real frequencies.")
  t <- sort(t)
  rows <- lapply(seq_len(nrow(configurations)), function(i) {
    a <- configurations$a[i]
    b <- configurations$b[i]
    m <- a / 2 + b / 2
    r <- b / 2 - a / 2
    support <- sprintf("{%g, %g}", a, b)
    do.call(rbind, lapply(c("cos", "sin"), function(probe) {
      f <- if (probe == "cos") cos else sin
      left <- f(t * a)
      right <- f(t * b)
      factored <- if (probe == "cos") 2 * abs(sin(m*t) * sin(r*t)) else
        2 * abs(cos(m*t) * sin(r*t))
      data.frame(configuration = as.character(configurations$configuration[i]),
                 support = support, a = a, b = b, m = m, r = r,
                 t = t, test_function = probe,
                 lower = pmin(left, right), upper = pmax(left, right),
                 amb = abs(left - right), factored = factored)
    }))
  })
  data <- do.call(rbind, rows)
  if (any(!is.finite(as.matrix(data[c("amb", "factored")]))))
    stop("Nonfinite probe values; support-frequency products may overflow.")
  data$support <- factor(data$support, unique(data$support))
  data$test_function <- factor(data$test_function, c("cos", "sin"))
  rownames(data) <- NULL
  data
}

validate_dirac_ambiguity_spectrum <- function(data, tolerance = 1e-10,
                                             denominator_tolerance = 1e-8) {
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0 ||
      length(denominator_tolerance) != 1L ||
      !is.finite(denominator_tolerance) || denominator_tolerance <= 0)
    stop("Validation tolerances must be positive finite scalars.")
  results <- lapply(split(data, data$configuration), function(d) {
    c <- d[d$test_function == "cos", ]
    s <- d[d$test_function == "sin", ]
    if (!nrow(c) || !identical(c$t, s$t)) stop("Probe grids must agree.")
    magnitude <- c$amb^2 + s$amb^2
    keep <- magnitude > denominator_tolerance
    if (!any(keep)) stop("No frequencies remain for the ratio check.")
    reflected_cos <- abs(cos(-c$b*c$t) - cos(-c$a*c$t))
    reflected_sin <- abs(sin(-s$b*s$t) - sin(-s$a*s$t))
    errors <- c(
      direct_vs_factored = max(abs(d$amb - d$factored)),
      squared_magnitude = max(abs(magnitude - 4*sin(c$r*c$t)^2)),
      ratio = max(abs(c$amb[keep]^2 / magnitude[keep] - sin(c$m[keep]*c$t[keep])^2)),
      reflection = max(abs(c$amb - reflected_cos), abs(s$amb - reflected_sin)),
      bounds = max(0, -d$amb, d$amb - 2),
      expectation_width = max(abs(d$amb - (d$upper - d$lower))),
      evenness = max(abs(c$amb - abs(cos(-c$a*c$t)-cos(-c$b*c$t))),
                     abs(s$amb - abs(sin(-s$a*s$t)-sin(-s$b*s$t)))),
      origin = if (any(d$t == 0)) max(abs(d$amb[d$t == 0])) else 0,
      common_zeros = {
        z <- dirac_common_zeros(c$t, c$r[1])
        max(0, abs(cos(c$a[1]*z)-cos(c$b[1]*z)),
            abs(sin(c$a[1]*z)-sin(c$b[1]*z)))
      })
    data.frame(configuration = d$configuration[1], check = names(errors),
               max_abs_error = unname(errors), passed = is.finite(errors) & errors <= tolerance)
  })
  results <- do.call(rbind, results)
  rownames(results) <- NULL
  if (any(!results$passed))
    stop("Dirac identities failed: ", paste(with(results[!results$passed, ],
      paste(configuration, check, sep = ": ")), collapse = ", "))
  results
}

plot_dirac_ambiguity_spectrum <- function(data, base_size = 11,
                                          show_common_zeros = FALSE) {
  # Reuse the established theme without adding its helpers to the caller.
  style <- new.env()
  sys.source("R/normal_ambiguity_functions.R", envir = style)
  p <- ggplot(data, aes(t, amb))
  if (show_common_zeros) {
    zeros <- do.call(rbind, lapply(split(data, data$support), function(d) {
      z <- dirac_common_zeros(d$t, d$r[1])
      data.frame(support = rep(d$support[1], length(z)), t = z)
    }))
    p <- p + geom_vline(data = zeros, aes(xintercept = t),
      colour = "#CCCCCC", linetype = "dashed", linewidth = 0.3)
  }
  pairs <- unique(data[c("support", "a", "b")])
  pair_labels <- ifelse(pairs$a == trunc(pairs$a) & pairs$b == trunc(pairs$b),
    sprintf("(%g,%g)", pairs$a, pairs$b), sprintf("(%g, %g)", pairs$a, pairs$b))
  names(pair_labels) <- as.character(pairs$support)
  p <- p + geom_hline(yintercept = 0, colour = "#AAAAAA", linewidth = 0.25) +
    geom_line(colour = "#185F8D", linewidth = 0.65) +
    facet_grid(support ~ test_function,
      labeller = labeller(support = pair_labels)) +
    scale_x_continuous(limits = range(data$t), breaks = function(x) pretty(x, n = 4),
      expand = expansion(mult = 0.015)) +
    scale_y_continuous(limits = c(0, 2), breaks = c(0, 1, 2),
      expand = expansion(mult = c(0.04, 0.06))) +
    labs(x = "Frequency t", y = "Ambiguity") +
    style$normal_plot_theme(base_size) +
    theme(legend.position = "none", strip.text.y = element_text(angle = 0))

  # Fill the empty corner above the row strips using the existing column
  # strip, so its typography, background, and alignment match cos and sin.
  # Return a grid grob, usable by ggsave() or grid::grid.draw().
  figure <- ggplotGrob(p)
  top <- figure$layout[grepl("^strip-t", figure$layout$name), ]
  right <- figure$layout[grepl("^strip-r", figure$layout$name), ]
  header <- figure$grobs[[which(grepl("^strip-t", figure$layout$name))[1]]]
  relabel <- function(grob) {
    if (inherits(grob, "text")) grob$label <- "(a,b)"
    if (length(grob$grobs)) grob$grobs <- lapply(grob$grobs, relabel)
    if (length(grob$children)) for (i in seq_along(grob$children))
      grob$children[[i]] <- relabel(grob$children[[i]])
    grob
  }
  gtable::gtable_add_grob(figure, relabel(header),
    t = min(top$t), b = max(top$b), l = min(right$l), r = max(right$r),
    name = "support-pair-header", clip = "off")
}

plot_dirac_ambiguity_spectrum_overlay <- function(data, base_size = 11,
                                                  show_common_zeros = TRUE) {
  style <- new.env()
  sys.source("R/normal_ambiguity_functions.R", envir = style)
  p <- ggplot(data, aes(t, amb))
  if (show_common_zeros) {
    zeros <- do.call(rbind, lapply(split(data, data$support), function(d) {
      z <- dirac_common_zeros(d$t, d$r[1])
      data.frame(support = rep(d$support[1], length(z)), t = z)
    }))
    p <- p + geom_vline(data = zeros, aes(xintercept = t),
      colour = "#999999", linetype = "dashed", linewidth = 0.3)
  }
  labels <- setNames(paste("S =", levels(data$support)), levels(data$support))
  probe_labels <- expression(C[X](t), S[X](t))
  p + geom_hline(yintercept = 0, colour = "#AAAAAA", linewidth = 0.25) +
    geom_line(aes(colour = test_function,
      linetype = test_function), linewidth = 0.65) +
    facet_grid(support ~ ., labeller = labeller(support = labels)) +
    scale_colour_manual(values = c(cos = "#185F8D", sin = "#D47720"),
      breaks = c("cos", "sin"), labels = probe_labels) +
    scale_linetype_manual(values = c(cos = "solid", sin = "longdash"),
      breaks = c("cos", "sin"), labels = probe_labels) +
    scale_x_continuous(limits = range(data$t),
      breaks = function(x) pretty(x, n = 4), expand = expansion(mult = 0.015)) +
    scale_y_continuous(limits = c(0, 2), breaks = c(0, 1, 2),
      expand = expansion(mult = c(0.04, 0.06))) +
    labs(x = "Frequency t", y = "Ambiguity", colour = NULL, linetype = NULL) +
    style$normal_plot_theme(base_size) +
    theme(legend.position = "bottom", legend.key.width = grid::unit(2, "lines"),
      strip.text.y = element_text(angle = 0))
}

export_dirac_ambiguity_spectrum <- function(plot, directory = "figures",
                                            width = 9, height = 4.8, dpi = 600,
                                            stem = "dirac_ambiguity_spectrum") {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(directory, paste0(stem, ".", c("pdf", "png")))
  for (path in paths) ggsave(path, plot, width = width, height = height,
    units = "in", dpi = dpi, bg = "white")
  invisible(paths)
}

