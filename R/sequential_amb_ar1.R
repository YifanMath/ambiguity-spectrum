# AR(1)-specific orchestration; shared centered-workflow functions are unchanged.
ar1_dates <- function(start_date, end_date) {
  parse <- function(x) {
    if (length(x) != 1L || is.na(x)) stop("Supply one YYYY-MM-DD date.")
    d <- tryCatch(as.Date(as.character(x), format = "%Y-%m-%d"), error = function(e) NA)
    if (is.na(d) || format(d, "%Y-%m-%d") != as.character(x)) stop("Dates must use YYYY-MM-DD.")
    d
  }
  a <- parse(start_date); b <- parse(end_date)
  if (a > b) stop("start_date must not follow end_date.")
  list(start = a, end = b)
}

ar1_price_coverage <- function(cache, dates) {
  !is.null(cache) && isTRUE(cache$from < dates$start) &&
    isTRUE(cache$through >= dates$end) && any(cache$prices$date < dates$start) &&
    isTRUE(max(cache$prices$date) >= dates$end-7)
}

ar1_select_returns <- function(prices, start_date, end_date) {
  dates <- ar1_dates(start_date, end_date)
  stopifnot(!anyNA(prices), all(is.finite(prices$close)), all(prices$close > 0),
            all(diff(prices$date) > 0))
  take <- which(prices$date >= dates$start & prices$date <= dates$end)
  if (!length(take)) stop("No trading observations within the requested dates.")
  if (take[1] == 1L) stop("A preceding trading close is required for the first eligible return.")
  p <- prices[c(take[1]-1L, take), ]
  rownames(p) <- NULL
  list(prices = p, returns = data.frame(date = p$date[-1], previous_date = head(p$date, -1),
                                        return = diff(log(p$close))))
}

load_ar1_analysis <- function(start_date, end_date, n = 100L, s = 50L, root = ".",
                              cache_dir = file.path(root, "results"), include_intercept = TRUE) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  dates <- ar1_dates(start_date, end_date)
  stopifnot(is.logical(include_intercept), length(include_intercept) == 1L,
            !is.na(include_intercept), length(n) == 1L, n >= 2, n == as.integer(n),
            length(s) == 1L, s >= 1, s == as.integer(s))
  price_file <- file.path(root, "data/sp500_ar1_prices.rds")
  cache <- if (file.exists(price_file)) readRDS(price_file) else NULL
  if (!ar1_price_coverage(cache, dates))
    stop("Supply data/sp500_ar1_prices.rds covering the requested dates; see data/README.md. No automatic download.")
  selected <- ar1_select_returns(cache$prices, start_date, end_date)
  config <- list(n = as.integer(n), s = as.integer(s), start_date = as.character(dates$start),
    end_date = as.character(dates$end), preprocessing = "ar1",
    include_intercept = include_intercept, return_scale = 100,
    u = seq(0, 6, by = 0.1), max_dx_sd = 0.025, min_nodes = 128L, cfl = 0.9, tolerance = 1e-10)
  key <- list(config = config, prices = selected$prices,
    source_md5 = unname(tools::md5sum(file.path(root, c("R/sequential_amb_ar1.R",
      "R/sequential_amb_functions.R", "R/normal_ambiguity_functions.R", "R/models_g_normal.R")))))
  data_file <- file.path(cache_dir, "sequential_amb_sp500_ar1.rds")
  old <- if (file.exists(data_file)) readRDS(data_file) else NULL
  if (!is.null(old) && identical(old$analysis_key, key)) return(old)
  raw_returns <- selected$returns
  scaled <- raw_returns; scaled$return <- 100*raw_returns$return
  processed <- preprocess_sequential_returns(scaled, "ar1", include_intercept = include_intercept)
  returns <- processed$returns
  windows <- construct_windows(returns, config$n, config$s)
  variance <- var(returns$return)
  if (!is.finite(variance) || variance <= 0) stop("A positive residual variance is required.")
  config$t <- config$u/sqrt(variance)
  interval <- setNames(range(windows$variance), c("lower", "upper"))
  settings <- list(max_dx = config$max_dx_sd*sqrt(variance), min_nodes = config$min_nodes, cfl = config$cfl)
  gkey <- list(t = config$t, interval = interval, settings = settings,
    source = unname(tools::md5sum(file.path(root, c("R/models_g_normal.R", "R/normal_ambiguity_functions.R")))))
  gfile <- file.path(cache_dir, "sequential_amb_sp500_ar1_g_cache.rds")
  g <- if (file.exists(gfile)) readRDS(gfile) else NULL
  if (is.null(g) || !identical(g$key, gkey)) {
    rows <- diagnostics <- refinements <- list()
    check_t <- config$t[unique(round(seq(1, length(config$t), length.out = 7)))]
    for (probe in c("cos", "sin")) {
      message("AR(1) G-normal ", probe, ": production and selected refinement")
      d <- do.call(g_normal_fourier, c(list(t = config$t, test_function = probe,
        var_lower = interval[1], var_upper = interval[2]), settings))
      diagnostics[[probe]] <- attr(d, "solver_diagnostics"); attr(d, "solver_diagnostics") <- NULL
      rows[[probe]] <- d
      fine <- g_normal_fourier(check_t, probe, interval[1], interval[2],
        max_dx = settings$max_dx/2, min_nodes = settings$min_nodes*2, cfl = settings$cfl)
      coarse <- d[match(check_t, d$t), ]
      refinements[[probe]] <- data.frame(t = check_t, test_function = probe,
        lower_difference = fine$lower-coarse$lower, upper_difference = fine$upper-coarse$upper,
        amb_difference = fine$amb-coarse$amb)
    }
    g <- list(key = gkey, data = do.call(rbind, rows), diagnostics = do.call(rbind, diagnostics),
              refinement = do.call(rbind, refinements))
    saveRDS(g, gfile)
  }
  normal <- do.call(rbind, lapply(c("cos", "sin"), function(probe)
    rbind(classical_normal_fourier(config$t, probe, variance),
          m_normal_fourier(config$t, probe, interval[1], interval[2]))))
  normal <- rbind(normal, g$data)
  normal$model <- c(Classical = "classical_normal", `M-normal` = "m_normal", `G-normal` = "g_normal")[as.character(normal$model)]
  normal$test_function <- as.character(normal$test_function)
  empirical <- compute_empirical_sincos(returns, windows, config$t)
  extrema <- summarize_amb(empirical, windows, "empirical_sp500")
  refinement_max <- max(abs(as.matrix(g$refinement[3:5])))
  if (refinement_max > 1e-3) warning("Selected G-normal refinement change exceeds 1e-3: ", refinement_max)
  result <- list(config = config, analysis_key = key,
    source = list(provider = "Yahoo Finance", symbol = "^GSPC", downloaded = cache$downloaded,
      price_period = range(selected$prices$date), return_period = range(raw_returns$date),
      residual_period = range(returns$date)),
    prices = selected$prices, raw_prices = cache$raw, raw_returns = raw_returns, scaled_returns = scaled,
    preprocessing = processed$details, returns = returns, windows = windows, 
    global_variance = variance, variance_interval = interval,
    empirical = list(curves = empirical, extrema = extrema),
    m_normal = list(variance_interval = interval, curves = compute_normal_sincos(windows, config$t)),
    g_normal = list(variance_interval = interval, settings = settings, results = g$data,
      diagnostics = g$diagnostics, refinement = g$refinement, refinement_max = refinement_max),
    summary = rbind(extrema[names(normal)], normal), created = Sys.time())
  result$validation <- validate_sequential_amb(result)
  stopifnot(all(raw_returns$date >= dates$start & raw_returns$date <= dates$end),
    identical(returns$date, raw_returns$date[-1]))
  saveRDS(result, data_file, compress = "xz")
  write.csv(result$summary, file.path(cache_dir, "sequential_amb_sp500_ar1_summary.csv"), row.names = FALSE)
  result
}

