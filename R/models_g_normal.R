# One-dimensional G-heat equation on PDE time [0, 1].
# Variance arguments are variances, not standard deviations.
# phi must be vectorized, continuous, and of at most polynomial growth.
# Grid evaluation checks cannot verify these mathematical assumptions.
g_normal_expectation <- function(phi, var_lower, var_upper, dx = 0.05,
                                 domain_half_width = NULL, cfl = 0.9,
                                 period = NULL) {
  scalar <- function(z) is.numeric(z) && !is.complex(z) &&
    length(z) == 1L && is.finite(z)
  if (!is.function(phi)) stop("phi must be a function.")
  if (!scalar(var_lower) || !scalar(var_upper) ||
      var_lower < 0 || var_upper < var_lower)
    stop("Require finite 0 <= var_lower <= var_upper.")
  if (!scalar(dx) || dx <= 0) stop("dx must be positive and finite.")
  if (!scalar(cfl) || cfl <= 0 || cfl > 0.9)
    stop("cfl must be in (0, 0.9].")
  if (!is.null(domain_half_width) &&
      (!scalar(domain_half_width) || domain_half_width <= 0))
    stop("domain_half_width must be positive and finite.")
  if (!is.null(period) && (!scalar(period) || period <= 0))
    stop("period must be positive and finite.")
  if (!is.null(period) && !is.null(domain_half_width))
    stop("Specify either period or domain_half_width, not both.")
  evaluate <- function(x) {
    y <- phi(x)
    if (!is.numeric(y) || is.complex(y) || !is.null(dim(y)) ||
        length(y) != length(x) || any(!is.finite(y)))
      stop("phi must return one finite real number per input grid point.")
    as.numeric(y)
  }
  if (var_upper == 0) {
    y <- evaluate(0)
    return(list(estimate = y, profile = data.frame(x = 0, value = y),
                settings = list(var_lower = var_lower, var_upper = var_upper,
                                dx = NA_real_, dt = 0, n_steps = 0,
                                cfl = 0, boundary = "degenerate: phi(0)",
                                domain_half_width = 0, period = period)))
  }
  if (is.null(period)) {
    if (is.null(domain_half_width))
      domain_half_width <- 8 * max(1, sqrt(var_upper))
    half_n <- max(1, ceiling(domain_half_width / dx))
    n <- 2 * half_n + 1
    h <- dx
  } else {
    n <- max(4, 2 * ceiling(period / (2 * dx)))
    half_n <- n / 2
    h <- period / n
  }
  # Reject infeasible requests before allocating arrays or entering long loops.
  steps <- ceiling(var_upper / (cfl * h^2))
  if (!is.finite(n) || !is.finite(steps) || n > 1e6 ||
      steps > 1e7 || n * steps > 2e9 || steps < 1)
    stop("Requested grid exceeds solver work limits; increase dx or reduce domain.")
  dt <- 1 / steps
  x <- if (is.null(period)) (-half_n:half_n) * h else
    ((seq_len(n) - 1) - half_n) * h
  u <- evaluate(x)
  if (is.null(period)) {
    interior <- 2:(n - 1)
    left <- interior - 1
    right <- interior + 1
  } else {
    interior <- seq_len(n)
    left <- c(n, seq_len(n - 1))
    right <- c(2:n, 1)
  }
  for (step in seq_len(steps)) {
    curvature <- (u[left] - 2 * u[interior] + u[right]) / h^2
    u[interior] <- u[interior] +
      0.5 * dt * pmax(var_lower * curvature, var_upper * curvature)
    if (any(!is.finite(u))) stop("Non-finite solution during time stepping.")
  }
  list(estimate = u[half_n + 1], profile = data.frame(x = x, value = u),
       settings = list(var_lower = var_lower, var_upper = var_upper,
                       dx = h, dt = dt, n_steps = steps,
                       cfl = var_upper * dt / h^2,
                       boundary = if (is.null(period)) "fixed initial endpoints" else
                         "periodic (caller asserts phi has this period)",
                       domain_half_width = half_n * h, period = period))
}

# Retain both solves so that profiles and numerical settings remain inspectable.
