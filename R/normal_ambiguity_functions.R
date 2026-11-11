if (!require(ggplot2, quietly = TRUE))
  stop("Install the required package: ggplot2")

# Computation and plotting have separate entry points. Sourcing this file does
# not run the PDE solver; plotting needs only the saved six-column data frame.
normal_model_order <- c("Classical", "M-normal", "G-normal")

check_normal_inputs <- function(t, var_lower, var_upper) {
  scalar <- function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L && is.finite(x)
  if (!is.numeric(t) || is.complex(t) || !length(t) || any(!is.finite(t)))
    stop("t must be a nonempty finite real vector.")
  if (!scalar(var_lower) || !scalar(var_upper) || var_lower < 0 || var_upper < var_lower)
    stop("Require finite variances 0 <= var_lower <= var_upper.")
}

normal_probe_rows <- function(t, model, test_function, lower, upper) {
  data.frame(t = t, model = factor(model, normal_model_order),
             test_function = factor(test_function, c("cos", "sin")),
             lower = lower, upper = upper, amb = upper - lower)
}

# M-normal is the family {N(0,v): var_lower <= v <= var_upper}.
# Lower/upper are the infimum/supremum over this family; bounds are VARIANCES.
m_normal_fourier <- function(t, test_function = c("cos", "sin"),
                             var_lower = 0.5, var_upper = 1) {
  test_function <- match.arg(test_function)
  check_normal_inputs(t, var_lower, var_upper)
  if (test_function == "cos") {
    lower <- exp(-var_upper * t^2 / 2)
    upper <- exp(-var_lower * t^2 / 2)
  } else lower <- upper <- rep(0, length(t))
  normal_probe_rows(t, "M-normal", test_function, lower, upper)
}

# A single centered N(0,variance) law: both expectations coincide.
classical_normal_fourier <- function(t, test_function = c("cos", "sin"), variance = 1) {
  d <- m_normal_fourier(t, match.arg(test_function), variance, variance)
  d$model <- factor("Classical", normal_model_order)
  d
}

# Reuse the project's G-heat solver at PDE time 1 and spatial zero.
# Upper = solve(phi); lower = -solve(-phi). No symmetry shortcut is imposed.
# For t != 0 the exact period is 2*pi/abs(t); t=0 is evaluated exactly.
g_normal_fourier <- function(t, test_function = c("cos", "sin"),
                             var_lower = 0.5, var_upper = 1,
                             max_dx = 0.025, min_nodes = 128L, cfl = 0.9) {
  test_function <- match.arg(test_function)
  check_normal_inputs(t, var_lower, var_upper)
  if (length(max_dx) != 1L || !is.finite(max_dx) || max_dx <= 0 ||
      length(min_nodes) != 1L || !is.finite(min_nodes) || min_nodes < 4 ||
      min_nodes != as.integer(min_nodes) || length(cfl) != 1L ||
      !is.finite(cfl) || cfl <= 0 || cfl > 0.9)
    stop("Require max_dx > 0, integer min_nodes >= 4, and 0 < cfl <= 0.9.")
  if (!exists("g_normal_expectation", mode = "function"))
    stop("First source R/models_g_normal.R to load the existing solver.")
  probe <- switch(test_function, cos = cos, sin = sin)
  diagnostics <- vector("list", length(t))
  rows <- lapply(seq_along(t), function(i) {
    frequency <- t[i]
    if (frequency == 0) {
      lower <- upper <- probe(0)
      diagnostics[[i]] <<- data.frame(t = frequency, test_function = test_function,
        period = NA_real_, dx = NA_real_, dt = 0, n_steps = 0, cfl = 0)
    } else {
      period <- 2 * pi / abs(frequency)
      h <- min(max_dx, period / min_nodes)
      phi <- function(x) probe(frequency * x)
      positive <- g_normal_expectation(phi, var_lower, var_upper,
                                      dx = h, cfl = cfl, period = period)
      negative <- g_normal_expectation(function(x) -phi(x), var_lower, var_upper,
                                      dx = h, cfl = cfl, period = period)
      upper <- positive$estimate
      lower <- -negative$estimate
      s <- positive$settings
      diagnostics[[i]] <<- data.frame(t = frequency, test_function = test_function,
        period = period, dx = s$dx, dt = s$dt, n_steps = s$n_steps, cfl = s$cfl)
    }
    normal_probe_rows(frequency, "G-normal", test_function, lower, upper)
  })
  d <- do.call(rbind, rows)
  attr(d, "solver_diagnostics") <- do.call(rbind, diagnostics)
  d
}

compute_normal_ambiguity <- function(t_min = -6, t_max = 6, n_t = 121L,
                                      var_lower = 0.5, var_upper = 1,
                                      classical_variance = 1,
                                      max_dx = 0.025, min_nodes = 128L, cfl = 0.9) {
  if (length(t_min) != 1L || length(t_max) != 1L ||
      !is.finite(t_min) || !is.finite(t_max) || t_max <= t_min ||
      length(n_t) != 1L || !is.finite(n_t) || n_t < 2 || n_t != as.integer(n_t))
    stop("Require finite t_min < t_max and integer n_t >= 2.")
  t <- seq(t_min, t_max, length.out = n_t)
  rows <- diagnostics <- list()
  for (probe in c("cos", "sin")) {
    message("Computing ", probe, " on ", n_t, " frequencies...")
    g <- g_normal_fourier(t, probe, var_lower, var_upper, max_dx, min_nodes, cfl)
    diagnostics[[probe]] <- attr(g, "solver_diagnostics")
    attr(g, "solver_diagnostics") <- NULL
    rows[[probe]] <- rbind(classical_normal_fourier(t, probe, classical_variance),
                          m_normal_fourier(t, probe, var_lower, var_upper), g)
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$model, d$test_function, d$t), ]
  rownames(d) <- NULL
  list(data = d, solver_diagnostics = do.call(rbind, diagnostics),
       settings = list(t_min = t_min, t_max = t_max, n_t = n_t,
         var_lower = var_lower, var_upper = var_upper,
         classical_variance = classical_variance,
         max_dx = max_dx, min_nodes = min_nodes, cfl = cfl))
}

# Tolerance accepts roundoff but never clips or replaces numerical observations.
validate_normal_ambiguity <- function(data, tolerance = 1e-10) {
  required <- c("t", "model", "test_function", "lower", "upper", "amb")
  if (!all(required %in% names(data)) || !nrow(data)) stop("Missing or empty data.")
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0)
    stop("Invalid tolerance.")
  if (anyNA(data[required]) || any(!is.finite(as.matrix(data[c("t", "lower", "upper", "amb")]))))
    stop("Non-finite data.")
  if (!setequal(as.character(data$model), normal_model_order) ||
      !setequal(as.character(data$test_function), c("cos", "sin")))
    stop("Expected all three models and both probes.")
  if (anyDuplicated(data[c("model", "test_function", "t")])) stop("Duplicate observations.")
  grids <- split(data$t, interaction(data$model, data$test_function, drop = FALSE))
  if (length(grids) != 6 || !all(vapply(grids, function(x)
      identical(sort(x), sort(grids[[1]])), logical(1)))) stop("Grids do not agree.")
  classical <- data$model == "Classical"
  m_sin <- data$model == "M-normal" & data$test_function == "sin"
  zero <- data$t == 0
  target <- as.numeric(data$test_function[zero] == "cos")
  checks <- c(ordered_bounds = all(data$lower <= data$upper + tolerance),
    nonnegative_ambiguity = all(data$amb >= -tolerance),
    ambiguity_is_width = all(abs(data$amb - (data$upper - data$lower)) <= tolerance),
    bounded_expectations = all(data$lower >= -1 - tolerance & data$upper <= 1 + tolerance),
    classical_zero = all(abs(data$amb[classical]) <= tolerance),
    m_sine_zero = all(abs(data$amb[m_sin]) <= tolerance),
    origin = all(abs(data$lower[zero] - target) <= tolerance &
                 abs(data$upper[zero] - target) <= tolerance & abs(data$amb[zero]) <= tolerance))
  if (!all(checks)) stop("Failed checks: ", paste(names(checks)[!checks], collapse = ", "))
  if (any(data$amb < 0)) warning("Tiny negative widths retained; inspect saved values.")
  if (!any(zero)) warning("Grid omits t=0; origin identities were not checked.")
  data.frame(check = names(checks), passed = unname(checks),
             note = ifelse(names(checks) == "origin" & !any(zero), "t=0 absent", ""))
}

# These helpers use only ggplot2 and patchwork; no computation calls occur here.
normal_plot_theme <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#ECECEC", linewidth = 0.3),
      strip.background = element_rect(fill = "#F5F5F5", colour = NA),
      legend.position = "top", legend.title = element_blank())
}

normal_plot_data <- function(data) {
  data$model <- factor(data$model, normal_model_order)
  data$test_function <- factor(data$test_function, c("cos", "sin"))
  data[order(data$model, data$test_function, data$t), ]
}

