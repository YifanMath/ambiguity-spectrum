# Source normal_ambiguity_functions.R first. No calculations run on sourcing.
# Fit once on the full scaled series, before constructing any windows.
preprocess_sequential_returns <- function(scaled_returns, method = c("center", "ar1"),
                                          include_intercept = TRUE) {
  method <- match.arg(method)
  stopifnot(is.logical(include_intercept), length(include_intercept) == 1L,
            !is.na(include_intercept))
  y <- scaled_returns$return
  stopifnot(length(y) >= 3L, all(is.finite(y)))
  if (method == "center") {
    out <- scaled_returns
    out$return <- y - mean(y)
    details <- list(method = method, mean_removed = mean(y), dropped = 0L,
                    fit_scope = "full scaled return series")
  } else {
    fit <- stats::lm(if (include_intercept) response ~ lagged else response ~ 0 + lagged,
                    data = data.frame(response = y[-1], lagged = head(y, -1)))
    if (fit$rank != 1L + as.integer(include_intercept) || any(!is.finite(stats::coef(fit))))
      stop("AR(1) regression is not identifiable for this series.")
    out <- scaled_returns[-1, , drop = FALSE]
    out$return <- unname(stats::residuals(fit))
    details <- list(method = method, include_intercept = include_intercept,
      intercept = if (include_intercept) unname(coef(fit)["(Intercept)"]) else 0,
      ar1 = unname(coef(fit)["lagged"]), dropped = 1L,
      fitted = unname(fitted(fit)), residual_sd = summary(fit)$sigma,
      fit_scope = paste("full scaled return series; OLS",
                        if (include_intercept) "with intercept" else "without intercept"))
  }
  rownames(out) <- NULL
  list(returns = out, details = details)
}

construct_windows <- function(returns, n = 100L, s = 50L) {
  stopifnot(n >= 2, n == as.integer(n), s >= 1, s == as.integer(s),
            nrow(returns) >= n, !anyNA(returns), all(is.finite(returns$return)))
  starts <- seq.int(1L, nrow(returns) - n + 1L, by = s)
  do.call(rbind, lapply(seq_along(starts), function(j) {
    a <- starts[j]; b <- a + n - 1L; x <- returns$return[a:b]
    data.frame(window_id = j, start_index = a, end_index = b,
      start_date = returns$date[a], end_date = returns$date[b],
      n = length(x), mean = mean(x), variance = var(x), sd = sd(x))
  }))
}

compute_empirical_sincos <- function(returns, windows, t) {
  do.call(rbind, lapply(seq_len(nrow(windows)), function(j) {
    x <- returns$return[windows$start_index[j]:windows$end_index[j]]
    phase <- outer(x, t, `*`)
    data.frame(window_id = windows$window_id[j], t = t,
      cos = colMeans(cos(phase)), sin = colMeans(sin(phase)))
  }))
}

summarize_amb <- function(curves, windows, model) {
  do.call(rbind, lapply(c("cos", "sin"), function(probe) {
    do.call(rbind, lapply(unique(curves$t), function(frequency) {
      d <- curves[curves$t == frequency, ]; y <- d[[probe]]
      lo <- d$window_id[which.min(y)]; hi <- d$window_id[which.max(y)]
      # First attaining window is recorded for ties; all values remain in curves.
      data.frame(model = model, test_function = probe, t = frequency,
        lower = min(y), upper = max(y), amb = max(y) - min(y),
        lower_window_id = lo, upper_window_id = hi,
        lower_start_date = windows$start_date[match(lo, windows$window_id)],
        lower_end_date = windows$end_date[match(lo, windows$window_id)],
        upper_start_date = windows$start_date[match(hi, windows$window_id)],
        upper_end_date = windows$end_date[match(hi, windows$window_id)])
    }))
  }))
}

compute_normal_sincos <- function(windows, t) {
  do.call(rbind, lapply(seq_len(nrow(windows)), function(j) {
    d <- classical_normal_fourier(t, "cos", windows$variance[j])
    data.frame(window_id = windows$window_id[j], t = t, cos = d$upper, sin = 0)
  }))
}

validate_sequential_amb <- function(x, tolerance = 1e-10) {
  d <- x$summary; w <- x$windows; e <- x$empirical$curves
  stopifnot(!anyNA(d), !anyNA(w), !anyNA(x$prices), !anyNA(x$returns),
            !anyNA(e), !anyNA(x$m_normal$curves))
  numeric_finite <- function(d) all(vapply(d[vapply(d, is.numeric, logical(1))],
                                          function(y) all(is.finite(y)), logical(1)))
  normal <- d[d$model != "empirical_sp500", ]
  normal$model <- c(classical_normal = "Classical", m_normal = "M-normal",
                    g_normal = "G-normal")[normal$model]
  normal_checks <- validate_normal_ambiguity(normal, tolerance)
  zero <- d$t == 0; target <- as.numeric(d$test_function[zero] == "cos")
  groups <- split(d$t, interaction(d$model, d$test_function))
  m <- d[d$model == "m_normal", ]
  wm <- summarize_amb(x$m_normal$curves, w, "m_normal")
  wm <- wm[match(paste(m$t, m$test_function), paste(wm$t, wm$test_function)), ]
  expected_w <- construct_windows(x$returns, x$config$n, x$config$s)
  empirical_summary <- summarize_amb(e, w, "empirical_sp500")
  observed <- d[d$model == "empirical_sp500", ]
  empirical_summary <- empirical_summary[match(paste(observed$t, observed$test_function),
    paste(empirical_summary$t, empirical_summary$test_function)), ]
  y <- x$scaled_returns$return
  method <- x$preprocessing$method
  if (method == "center") {
    expected <- y - mean(y)
    expected_dates <- x$scaled_returns$date
    preprocessing_ok <- abs(x$preprocessing$mean_removed - mean(y)) <= tolerance
  } else if (method == "ar1") {
    expected <- y[-1] - x$preprocessing$intercept - x$preprocessing$ar1 * head(y, -1)
    expected_dates <- x$scaled_returns$date[-1]
    # Without an intercept only lag-residual orthogonality is required;
    # a zero residual mean would incorrectly impose additional centering.
    intercept_ok <- if (isFALSE(x$preprocessing$include_intercept))
      identical(x$preprocessing$intercept, 0) else abs(mean(x$returns$return)) <= tolerance
    preprocessing_ok <- intercept_ok &&
      abs(mean(x$returns$return * head(y, -1))) <= tolerance
  } else stop("Unknown preprocessing method.")
  checks <- c(preprocessing = identical(method, x$config$preprocessing) &&
      preprocessing_ok && identical(x$returns$date, expected_dates) &&
      length(x$returns$return) == length(expected) &&
      max(abs(x$returns$return - expected)) <= tolerance,
    return_scaling = identical(x$config$return_scale, 100) &&
      identical(x$scaled_returns$return, 100 * x$raw_returns$return) &&
      max(abs(x$raw_returns$return-diff(log(x$prices$close)))) <= tolerance,
    finite_data = all(vapply(list(d, w, e, x$prices, x$returns,
      x$m_normal$curves), numeric_finite, logical(1))),
    windows_reproduce = identical(w, expected_w),
    window_size = all(w$n == x$config$n & w$end_index - w$start_index + 1 == x$config$n),
    window_step = all(diff(w$start_index) == x$config$s),
    full_window_grid = nrow(e) == nrow(w) * length(x$config$t) &&
      !anyDuplicated(e[c("window_id", "t")]) &&
      all(vapply(split(e$t, e$window_id), function(t) identical(t, x$config$t), logical(1))),
    common_grid = length(groups) == 8 && all(vapply(groups, function(t)
      identical(sort(t), sort(x$config$t)), logical(1))),
    ordered_bounds = all(d$lower <= d$upper + tolerance),
    nonnegative_ambiguity = all(d$amb >= -tolerance),
    width_identity = all(abs(d$amb - (d$upper - d$lower)) <= tolerance),
    bounded_probes = all(d$lower >= -1-tolerance & d$upper <= 1+tolerance),
    origin = any(zero) && all(abs(d$lower[zero]-target) <= tolerance &
      abs(d$upper[zero]-target) <= tolerance & abs(d$amb[zero]) <= tolerance),
    empirical_origin = all(e$cos[e$t == 0] == 1 & e$sin[e$t == 0] == 0),
    shared_variance_interval = identical(x$m_normal$variance_interval, x$g_normal$variance_interval) &&
      identical(x$m_normal$variance_interval, x$variance_interval) &&
      identical(unname(x$variance_interval), range(w$variance)),
    empirical_envelope = max(abs(observed$lower-empirical_summary$lower),
      abs(observed$upper-empirical_summary$upper)) <= tolerance,
    m_window_envelope = max(abs(m$lower-wm$lower), abs(m$upper-wm$upper)) <= tolerance,
    global_variance = identical(x$global_variance, var(x$returns$return)))
  if (!all(checks)) stop("Failed: ", paste(names(checks)[!checks], collapse = ", "))
  if (any(d$amb < 0)) warning("Negative widths retained; inspect raw results.")
  rbind(data.frame(check = names(checks), passed = unname(checks), note = ""), normal_checks)
}
