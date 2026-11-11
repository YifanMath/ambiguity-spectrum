# Run with source("scripts/03_log_return_spectrum.R") or Rscript scripts/03_log_return_spectrum.R.
# Only the named runner is retained in the caller; analysis variables stay local.
run_log_return_spectrum <- local({
  entry_name <- "03_log_return_spectrum.R"
  source_files <- as.character(unlist(lapply(sys.frames(), function(frame) {
    path <- frame$ofile
    # source(chdir = TRUE) retains its original working directory in this frame.
    if (length(path) && !grepl("^(/|[A-Za-z]:|~)", path) && length(frame$owd))
      path <- file.path(frame$owd, path)
    path
  }), use.names = FALSE))
  matching <- source_files[basename(source_files) == entry_name]
  direct <- !length(source_files)
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  args <- gsub("~+~", " ", args, fixed = TRUE) # Rscript encodes spaces in --file.
  entry <- if (length(matching)) tail(matching, 1L) else if (direct && length(args) == 1L &&
    basename(sub("^--file=", "", args)) == entry_name) sub("^--file=", "", args) else NULL
  # Bootstrap the shared path checks without relying on the caller's working directory.
  candidate <- if (length(entry)) dirname(dirname(normalizePath(entry, mustWork = TRUE))) else getwd()
  support <- file.path(candidate, "R/workflow.R")
  if (!file.exists(support)) stop("Cannot locate the project. Open its RStudio project or source the entry script by absolute path.")
  sys.source(support, envir = environment())
  project_root <- workflow_root(candidate)
  function(root = project_root) {
    root <- workflow_root(root)
    previous_wd <- setwd(root)
    on.exit(setwd(previous_wd), add = TRUE)
    if (!require(ggplot2, quietly = TRUE))
      stop("Install the required package: ggplot2")


    # setup
    for (file in c("normal_ambiguity_functions", "sequential_amb_functions",
                   "models_g_normal", "sequential_amb_ar1", "sequential_amb_plotting"))
      source(file.path(root, "R", paste0(file, ".R")), local = TRUE)

    n_values <- c(51, 101, 151)       # Odd centered rolling-window lengths.
    B <- 100L                        # Common saved Monte Carlo replications.
    window_sizes <- n_values         # Existing spectrum/plotting interface.
    # Legacy export identifiers match the base paper-figure filenames only.
    # Computation and diagnostic labels retain n = 51, 101, 151.
    figure_filename_windows <- c(50, 100, 150)
    step_size <- 1
    mc_seed <- 20260916
    # Optional explicit saved file; NULL searches the existing innovation directory.
    innovation_file_override <- file.path(root, "data", "standard_normal_B100_N4553_seed20260916.rds")
    stopifnot(identical(n_values, c(51, 101, 151)), B == 100L,
      all(n_values %% 2 == 1), all((n_values - 1) / 2 == floor((n_values - 1) / 2)))
    price_cache_file <- file.path(root, "data/sp500_ar1_prices.rds")
    if (!file.exists(price_cache_file))
      stop("Missing data/sp500_ar1_prices.rds. Run source(\"scripts/01_download_data.R\") first, or supply the authorized paper snapshot.")
    price_md5 <- unname(tools::md5sum(price_cache_file))
    paper_price_md5 <- "5057a4618924efe7fddacfb3059ee815"
    if (!identical(price_md5, paper_price_md5))
      warning("Price file differs from the paper snapshot. Check data/README.md; exact reproduction is not guaranteed.")
    price_cache <- readRDS(price_cache_file)
    # Select the complete requested return-date range from the saved snapshot.
    # A preceding saved close supplies the first return; no residual-count cap.
    source_start_date <- "2000-01-03"
    source_end_date <- "2018-02-07"
    available_returns <- ar1_select_returns(price_cache$prices,
      source_start_date, source_end_date)$returns
    scaled_returns_full <- available_returns
    scaled_returns_full$return <- 100 * scaled_returns_full$return
    processed_full <- preprocess_sequential_returns(scaled_returns_full, "ar1",
      include_intercept = FALSE)
    observed_returns <- processed_full$returns
    X <- observed_returns$return
    N <- length(X)                    # Full residual count after filtering; no cap.
    fit_start_date <- source_start_date
    start_date <- as.character(observed_returns$date[1L])
    end_date <- as.character(tail(observed_returns$date, 1L))
    stopifnot(N == nrow(observed_returns),
      all(available_returns$date >= as.Date(source_start_date)),
      all(available_returns$date <= as.Date(source_end_date)),
      N == nrow(available_returns) - 1L, N >= max(n_values),
      identical(observed_returns$date, available_returns$date[-1L]),
      all(diff(observed_returns$date) > 0), all(is.finite(X)),
      ar1_price_coverage(price_cache, ar1_dates(fit_start_date, end_date)))
    figure_width <- 10
    figure_height <- 4.5
    png_dpi <- 600
    output_dir <- file.path(root, "figures")


    # innovation-preflight
    cat(sprintf("Full residual sample: N = %d; start_date = %s; end_date = %s\n",
      N, start_date, end_date))
    mc_load_innovations <- function(B, N, seed, directory, file = NULL) {
      candidates <- if (!is.null(file)) file else sort(list.files(directory,
        pattern = "^standard_normal_.*[.]rds$", full.names = TRUE))
      expected_rng <- c("Mersenne-Twister", "Inversion", "Rejection")
      inspected <- character()
      for (candidate in candidates) {
        saved <- tryCatch(readRDS(candidate), error = function(e) NULL)
        valid <- is.list(saved) && is.list(saved$settings) &&
          is.matrix(saved$Z) && is.numeric(saved$Z)
        if (!valid) {
          inspected <- c(inspected, paste(basename(candidate), "invalid object"))
          next
        }
        inspected <- c(inspected, sprintf("%s: %d x %d", basename(candidate),
          nrow(saved$Z), ncol(saved$Z)))
        compatible <- identical(saved$settings$seed, seed) &&
          identical(saved$settings$rng, expected_rng) &&
          isTRUE(saved$settings$B == nrow(saved$Z)) &&
          isTRUE(saved$settings$N == ncol(saved$Z)) &&
          nrow(saved$Z) >= B && ncol(saved$Z) >= N
        if (!compatible || any(!is.finite(saved$Z))) next
        saved$source_settings <- saved$settings
        saved$Z <- saved$Z[seq_len(B), seq_len(N), drop = FALSE]
        saved$settings$B <- as.integer(B)
        saved$settings$N <- as.integer(N)
        saved$file <- normalizePath(candidate)
        stopifnot(identical(dim(saved$Z), c(as.integer(B), as.integer(N))))
        return(saved)
      }
      stop(sprintf(paste0("Saved innovations require at least B=%d replications x N=%d observations ",
        "with matching seed/RNG metadata. Found: %s. Supply a compatible saved file via ",
        "innovation_file_override. No innovations were generated or extended."),
        B, N, if (length(inspected)) paste(inspected, collapse = "; ") else "no saved files"))
    }

    mc_innovations <- mc_load_innovations(B, N, mc_seed,
      file.path(root, "data"), file = innovation_file_override)
    mc_innovation_file <- mc_innovations$file

    # prepare
    run_id <- paste0(sprintf("%s_to_%s_step_%s_N%s", start_date, end_date, step_size, N),
                     "_no_intercept_rolling_sim")
    analyses <- lapply(window_sizes, function(n)
      load_ar1_analysis(fit_start_date, end_date, n, step_size, root = root,
        include_intercept = FALSE,
        cache_dir = file.path(root, "results/ar1_windows", run_id, paste0("n", n))))

    # Verify every full-sample residual is retained, without changing its order.
    stopifnot(all(vapply(analyses, function(x)
      nrow(x$returns) == N && identical(x$returns, processed_full$returns), logical(1))))

    # Identical source series and frequency grids give identical horizontal scales.
    stopifnot(all(vapply(analyses, function(x)
      identical(x$returns, analyses[[1]]$returns) &&
        identical(x$config$t, analyses[[1]]$config$t) && all(x$config$t >= 0),
      logical(1))))

    standardized_frequency_grid <- seq(0, 6, by = 0.1)
    frequency_grid <- analyses[[1]]$config$t
    stopifnot(identical(analyses[[1]]$config$u, standardized_frequency_grid))
    observed_returns <- analyses[[1]]$returns
    fitted_global_variance <- analyses[[1]]$global_variance

    # window-design
    window_design <- do.call(rbind, lapply(analyses, function(x)
      data.frame(window_size = x$config$n, step = x$config$s,
        windows = nrow(x$windows), midpoint_half_width = (x$config$n - 1) / 2,
        extended_observations_per_end = (x$config$n - 1) / 2)))

    # paper-numerical-quantities
    # ------------------------------------------------------------
    # Numerical quantities reported in the paper
    # ------------------------------------------------------------
    # Reuse var(residuals): centered sample variance with denominator N - 1,
    # including for the no-intercept fit (not the uncentered mean square).
    sigma_hat <- sqrt(fitted_global_variance)
    stopifnot(identical(fitted_global_variance, var(observed_returns$return)),
      identical(frequency_grid, standardized_frequency_grid / sigma_hat))

    # Stored rolling sample variances use denominator n - 1. Verify their
    # extrema are exactly the intervals supplied to BOTH normal benchmarks.
    paper_variance_intervals <- do.call(rbind, lapply(analyses, function(x) {
      interval <- x$variance_interval
      stopifnot(x$config$s == 1L,
        identical(x$global_variance, fitted_global_variance),
        identical(unname(interval), range(x$windows$variance)),
        identical(interval, x$m_normal$variance_interval),
        identical(interval, x$g_normal$variance_interval))
      data.frame(n = x$config$n, m = nrow(x$windows),
        min_variance = unname(interval[1]), max_variance = unname(interval[2]))
    }))

    # Fixed decimal formatting makes the values easy to copy and check.
    cat(sprintf("Full-sample residuals: N = %d; variance denominator = %d\n",
      nrow(observed_returns), nrow(observed_returns) - 1L))
    cat(sprintf("Residual variance (sigma_hat^2) = %.12f\nsigma_hat = %.12f\n\n",
      fitted_global_variance, sigma_hat))
    cat("Rolling sample-variance intervals (step = 1; denominator n - 1):\n")
    for (i in seq_len(nrow(paper_variance_intervals))) {
      row <- paper_variance_intervals[i, ]
      cat(sprintf("n = %d; m = %d; min = %.12f; max = %.12f\n",
        row$n, row$m, row$min_variance, row$max_variance))
    }
    cat(sprintf(paste0("\nFrequency grid: %d points; u from %.12f to %.12f\n",
      "t = u / sigma_hat; sigma_hat = %.12f\nmin(t) = %.12f; max(t) = %.12f\n"),
      length(frequency_grid), min(standardized_frequency_grid),
      max(standardized_frequency_grid), sigma_hat,
      min(frequency_grid), max(frequency_grid)))

    # theoretical-plot-functions
    # Original plotting expression and common y-range; captions stay in Rmd prose.
    ambiguity_limits <- c(0, max(vapply(analyses,
      function(x) max(x$summary$amb), numeric(1))))
    paper_plots <- lapply(analyses, function(stored) {
      plot <- plot_sequential_amb(stored)
      # Relabel the existing scales while retaining their colors, lines and markers.
      legend_labels <- c("S&P 500 windows" = "Filtered log returns",
        "Classical normal" = "Classical normal", "M-normal" = "M-normal",
        "G-normal" = "G-normal")
      for (aesthetic in c("colour", "linetype", "shape")) {
        scale <- plot$scales$get_scales(aesthetic)
        scale$breaks <- names(legend_labels)
        scale$labels <- unname(legend_labels)
      }
      plot + coord_cartesian(ylim = ambiguity_limits) +
        facet_wrap(~test_function, nrow = 1,
          labeller = as_labeller(c("Cosine ambiguity" = "cos", "Sine ambiguity" = "sin"))) +
        labs(x = "Frequency t", y = "Ambiguity", caption = NULL,
          colour = NULL, linetype = NULL, shape = NULL) +
        guides(colour = guide_legend(nrow = 1),
          linetype = guide_legend(nrow = 1),
          shape = guide_legend(nrow = 1)) +
        theme(legend.position = "bottom", legend.direction = "horizontal")
    })

    # mc-settings
    num_sim <- B
    envelope_level <- 0.95
    force_rerun_mc <- FALSE
    alpha <- 1 - envelope_level
    lower_prob <- alpha / 2
    upper_prob <- 1 - alpha / 2
    stopifnot(is.logical(force_rerun_mc), length(force_rerun_mc) == 1L,
              !is.na(force_rerun_mc), length(num_sim) == 1L, is.finite(num_sim), num_sim >= 2,
              num_sim == as.integer(num_sim), length(envelope_level) == 1L,
              is.finite(envelope_level), envelope_level > 0, envelope_level < 1,
              mc_seed >= 0, mc_seed == as.integer(mc_seed),
              mc_seed + num_sim - 1 <= .Machine$integer.max)
    level_text <- paste0(format(100 * envelope_level, trim = TRUE), "%")
    envelope_label <- paste("Pointwise", level_text, "Monte Carlo envelope")
    mc_dir <- file.path(root, "results/paper_mc", run_id, paste0("seed", mc_seed))
    dir.create(mc_dir, recursive = TRUE, showWarnings = FALSE)
    mc_cache_files <- setNames(
      file.path(mc_dir, paste0("w", window_sizes, "_replications.rds")),
      as.character(window_sizes))

    # mc-functions
    # Innovations are independent of all fitted variance/volatility quantities.
    centered_rolling_scale <- function(X, n) {
      N <- length(X)
      stopifnot(n >= 3, n <= N, n == as.integer(n), n %% 2 == 1,
        all(is.finite(X)))
      h <- (n - 1) / 2
      stopifnot(h == as.integer(h))
      interior <- seq.int(h + 1L, N - h)
      var_hat <- rep(NA_real_, N)
      var_hat[interior] <- vapply(interior, function(k) {
        indices <- seq.int(k - h, k + h)
        stopifnot(length(indices) == n, indices[h + 1L] == k,
          indices[1L] + indices[n] == 2 * k)
        var(X[indices])             # Usual centered sample variance, denominator n - 1.
      }, numeric(1))
      var_hat[seq_len(h)] <- var_hat[interior[1L]]
      var_hat[seq.int(N - h + 1L, N)] <- var_hat[tail(interior, 1L)]
      sigma_hat <- sqrt(var_hat)
      stopifnot(length(var_hat) == N, length(sigma_hat) == N,
        !anyNA(var_hat), !anyNA(sigma_hat), all(is.finite(sigma_hat)),
        all(var_hat >= 0))
      list(n = n, h = h, interior = interior, variance = var_hat, sd = sigma_hat)
    }

    mc_draw_paths <- function(stored, sigma_hat, z) {
      stopifnot(length(z) == nrow(stored$returns), length(sigma_hat) == length(z),
        all(is.finite(z)), all(is.finite(sigma_hat)), all(sigma_hat >= 0))
      paths <- list(classical_simulation = sqrt(stored$global_variance) * z,
                    rolling_normal = sigma_hat * z)
      stopifnot(all(lengths(paths) == nrow(stored$returns)))
      paths
    }

    mc_spectrum <- function(values, stored, model) {
      curves <- compute_empirical_sincos(
        data.frame(date = stored$returns$date, return = values),
        stored$windows, stored$config$t)
      d <- summarize_amb(curves, stored$windows, model)
      data.frame(model = d$model, test_function = d$test_function,
                 frequency = d$t, ambiguity_value = d$amb)
    }

    mc_run_window <- function(stored, num_sim, seed, cache_file, innovations, sigma_hat,
                              innovation_md5, force_rerun = FALSE) {
      # The centered scale is fitted once before calling this function.
      stopifnot(length(sigma_hat) == nrow(stored$returns),
        identical(stored$windows, construct_windows(stored$returns, stored$config$n, stored$config$s)),
        all(stored$config$t >= 0), sum(stored$config$t == 0) == 1)
      stopifnot(identical(dim(innovations$Z), c(as.integer(num_sim), nrow(stored$returns))))
      key <- list(implementation_md5 = unname(tools::md5sum("scripts/03_log_return_spectrum.R")),
        seed = seed, innovation_settings = innovations$settings,
        innovation_md5 = innovation_md5, analysis_key = stored$analysis_key,
        dates = stored$returns$date, windows = stored$windows, frequency = stored$config$t,
        global_variance = stored$global_variance, rolling_sd = sigma_hat,
        design = "centered sample variance with constant endpoint extension",
        draw_code = body(mc_draw_paths), spectrum_code = body(mc_spectrum),
        scale_code = body(centered_rolling_scale), run_code = body(mc_run_window),
        helper_hash = unname(tools::md5sum(file.path(root,
          c("R/sequential_amb_functions.R", "R/sequential_amb_ar1.R")))))
      cache <- if (!force_rerun && file.exists(cache_file)) readRDS(cache_file) else NULL
      compatible <- !is.null(cache) && identical(cache$key, key)
      if (!compatible) cache <- list(key = key, completed = 0L, spectra = NULL)
      reused <- min(cache$completed, num_sim)
      metadata_changed <- !identical(cache$requested_num_sim, num_sim)
      cache$requested_num_sim <- num_sim
      if (cache$completed < num_sim) for (b in seq.int(cache$completed + 1L, num_sim)) {
        paths <- mc_draw_paths(stored, sigma_hat, innovations$Z[b, ])
        rows <- do.call(rbind, lapply(names(paths), function(model) {
          d <- mc_spectrum(paths[[model]], stored, model)
          data.frame(window_size = stored$config$n, simulation_id = b, d)
        }))
        stopifnot(nrow(rows) == 4 * length(stored$config$t),
          all(is.finite(rows$ambiguity_value)), all(rows$ambiguity_value >= 0),
          all(rows$ambiguity_value <= 2), all(rows$ambiguity_value[rows$frequency == 0] == 0))
        cache$spectra <- rbind(cache$spectra, rows)
        cache$completed <- b
        # Atomic per-replication checkpoint; extending num_sim keeps prior draws.
        temporary <- tempfile("mc-", tmpdir = dirname(cache_file))
        saveRDS(cache, temporary)
        stopifnot(file.rename(temporary, cache_file))
        if (b %% 10 == 0) message("Window ", stored$config$n, ": ", b, "/", num_sim)
      }
      # Update request metadata when a compatible cache already contained enough draws.
      if (reused == num_sim && metadata_changed) {
        temporary <- tempfile("mc-", tmpdir = dirname(cache_file))
        saveRDS(cache, temporary)
        stopifnot(file.rename(temporary, cache_file))
      }
      d <- cache$spectra[cache$spectra$simulation_id <= num_sim, ]
      stopifnot(nrow(d) == num_sim * 4 * length(stored$config$t),
        !anyDuplicated(d[c("simulation_id", "model", "test_function", "frequency")]),
        identical(sort(unique(d$simulation_id)), seq_len(num_sim)),
        all(d$window_size == stored$config$n))
      attr(d, "cache_status") <- data.frame(window_size = stored$config$n,
        requested = num_sim, reused = reused, simulated = num_sim - reused,
        cache_file = cache_file)
      d
    }

    mc_summarize <- function(spectra, lower_prob, upper_prob) {
      groups <- split(spectra, interaction(spectra[c("window_size", "model",
        "test_function", "frequency")], drop = TRUE))
      d <- do.call(rbind, lapply(groups, function(x) {
        q <- quantile(x$ambiguity_value, probs = c(lower_prob, upper_prob), type = 7, names = FALSE)
        data.frame(x[1, c("window_size", "model", "test_function", "frequency")],
                   median = median(x$ambiguity_value), lower = q[1], upper = q[2])
      }))
      d <- d[order(d$window_size, d$model, d$test_function, d$frequency), ]
      rownames(d) <- NULL
      stopifnot(all(d$lower <= d$median & d$median <= d$upper))
      d
    }

    # mc-compute
    # Reuse the matrix loaded once by the early saved-innovation preflight.
    rolling_scales <- setNames(lapply(n_values, function(n) centered_rolling_scale(X, n)),
      as.character(n_values))
    rolling_variance_paths <- lapply(rolling_scales, `[[`, "variance")
    rolling_sd_paths <- lapply(rolling_scales, `[[`, "sd")
    # B x N matrices, all formed from the SAME saved innovation matrix.
    simulated_paths <- lapply(rolling_sd_paths, function(sigma_hat) {
      paths <- sweep(mc_innovations$Z, 2L, sigma_hat, `*`)
      stopifnot(identical(dim(paths), c(as.integer(B), as.integer(N))),
        all(is.finite(paths)))
      paths
    })
    mc_innovation_md5 <- unname(tools::md5sum(mc_innovation_file))
    mc_by_window <- lapply(analyses, function(stored)
      mc_run_window(stored, num_sim, mc_seed,
        mc_cache_files[[as.character(stored$config$n)]],
        innovations = mc_innovations, sigma_hat = rolling_sd_paths[[as.character(stored$config$n)]],
        innovation_md5 = mc_innovation_md5,
        force_rerun = force_rerun_mc))
    mc_cache_status <- do.call(rbind, lapply(mc_by_window, attr, "cache_status"))
    mc_spectra <- do.call(rbind, lapply(mc_by_window, function(d) {
      attr(d, "cache_status") <- NULL
      d
    }))
    print(mc_cache_status[c("window_size", "requested", "reused", "simulated")], row.names = FALSE)
    mc_summary <- mc_summarize(mc_spectra, lower_prob, upper_prob)
    observed_spectra <- do.call(rbind, lapply(analyses, function(stored) {
      d <- stored$summary[stored$summary$model == "empirical_sp500", ]
      data.frame(window_size = stored$config$n, model = "empirical_sp500",
        test_function = d$test_function, frequency = d$t, ambiguity_value = d$amb)
    }))

    # mc-validation
    mc_validation <- do.call(rbind, lapply(analyses, function(stored) {
      n <- stored$config$n
      # Verify the common innovation row is scaled by the fitted variances.
      z <- mc_innovations$Z[1L, ]
      scale <- rolling_scales[[as.character(n)]]
      paths <- mc_draw_paths(stored, scale$sd, z)
      stopifnot(identical(paths$classical_simulation, sqrt(stored$global_variance) * z),
        identical(paths$rolling_normal, scale$sd * z),
        identical(paths$rolling_normal, unname(simulated_paths[[as.character(n)]][1L, ])),
        identical(scale$variance[scale$interior], stored$windows$variance))
      for (model in names(paths)) {
        actual <- mc_spectrum(paths[[model]], stored, model)
        saved_first <- mc_spectra[mc_spectra$window_size == n &
          mc_spectra$simulation_id == 1L & mc_spectra$model == model, ]
        stopifnot(identical(actual$frequency, saved_first$frequency),
          identical(actual$ambiguity_value, saved_first$ambiguity_value))
      }
      # Full observed statistic check, once per size, never within replications.
      observed <- mc_spectrum(stored$returns$return, stored, "empirical_sp500")
      saved <- observed_spectra[observed_spectra$window_size == n, ]
      stopifnot(identical(observed$frequency, saved$frequency),
                identical(observed$ambiguity_value, saved$ambiguity_value))
      data.frame(window_size = n, observed_exact = TRUE,
                 windows_grid_and_fixed_variances = TRUE, saved_innovation_scaling_checked = TRUE)
    }))

    # mc-plot-functions
    mc_ambiguity_limits <- c(0, max(observed_spectra$ambiguity_value, mc_summary$upper))
    mc_plot <- function(n) {
      decorate <- function(d) {
        d$model <- factor(d$model, c("empirical_sp500", "classical_simulation", "rolling_normal"),
          c("Filtered log returns", "Classical-normal simulation", "Rolling-normal simulation"))
        d$test_function <- factor(d$test_function, c("cos", "sin"),
          c("cos", "sin"))
        d
      }
      empirical <- decorate(observed_spectra[observed_spectra$window_size == n, ])
      simulated <- decorate(mc_summary[mc_summary$window_size == n, ])
      colours <- c("Filtered log returns" = "#185F8D", "Classical-normal simulation" = "#444444",
                   "Rolling-normal simulation" = "#AC522C")
      ggplot() +
        geom_ribbon(data = simulated,
          aes(frequency, ymin = lower, ymax = upper, fill = model), alpha = 0.16) +
        geom_line(data = simulated,
          aes(frequency, median, colour = model, linetype = model), linewidth = 0.75) +
        geom_line(data = empirical,
          aes(frequency, ambiguity_value, colour = model, linetype = model), linewidth = 0.8) +
        facet_wrap(~test_function, nrow = 1) +
        scale_colour_manual(name = NULL, values = colours, breaks = names(colours), drop = FALSE) +
        scale_fill_manual(values = colours, guide = "none") +
        scale_linetype_manual(name = NULL, values = c("Filtered log returns" = "solid",
          "Classical-normal simulation" = "dotted", "Rolling-normal simulation" = "dashed"),
          breaks = names(colours), drop = FALSE) +
        coord_cartesian(xlim = range(analyses[[1]]$config$t), ylim = mc_ambiguity_limits) +
        labs(x = "Frequency t", y = "Ambiguity") +
        guides(colour = guide_legend(nrow = 1),
          linetype = guide_legend(nrow = 1)) +
        normal_plot_theme() + theme(legend.position = "bottom",
          legend.direction = "horizontal", legend.text = element_text(size = 9))
    }
    mc_plots <- lapply(window_sizes, mc_plot)

    # diagnostic-functions
    diagnostic_replication <- 1L
    diagnostic_height <- 7.5
    diagnostic_plots <- lapply("101", function(key) {
      d <- data.frame(date = rep(observed_returns$date, 3L),
        value = c(X, rolling_sd_paths[[key]], simulated_paths[[key]][diagnostic_replication, ]),
        panel = factor(rep(c("Filtered log returns / residuals",
          "Rolling standard deviation", "Simulated path (b = 1)"), each = N),
          levels = c("Filtered log returns / residuals", "Rolling standard deviation",
            "Simulated path (b = 1)")))
      ggplot(d, aes(date, value)) +
        geom_line(colour = "#185F8D", linewidth = 0.3) +
        facet_wrap(~panel, ncol = 1, scales = "free_y") +
        scale_x_date(limits = range(observed_returns$date)) +
        labs(x = "Date", y = "Percentage points") + normal_plot_theme()
    })
    names(diagnostic_plots) <- "101"

    # mc-export
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    level_tag <- gsub("\\.", "p", format(100 * envelope_level, trim = TRUE))
    mc_tag <- paste0("B", num_sim, "_level", level_tag)
    write.csv(mc_spectra, file.path(mc_dir, paste0("B", num_sim, "_spectra.csv")), row.names = FALSE)
    write.csv(mc_summary, file.path(mc_dir, paste0(mc_tag, "_summary.csv")), row.names = FALSE)
    saveRDS(list(settings = list(num_sim = num_sim, envelope_level = envelope_level,
      lower_prob = lower_prob, upper_prob = upper_prob, seed = mc_seed, quantile_type = 7,
      run_id = run_id, innovation_file = mc_innovation_file,
      innovation_md5 = mc_innovation_md5, N = N, start_date = start_date, end_date = end_date,
      n_values = n_values), spectra = mc_spectra, summary = mc_summary,
      observed = observed_spectra, validation = mc_validation,
      rolling_variance_paths = rolling_variance_paths, rolling_sd_paths = rolling_sd_paths,
      simulated_paths = simulated_paths, dates = observed_returns$date),
      file.path(mc_dir, paste0(mc_tag, "_assessment.rds")))
    for (i in seq_along(window_sizes)) for (ext in c("pdf", "png"))
      ggsave(file.path(output_dir, paste0("amb_spec_sp500_ar1_mc_w",
        figure_filename_windows[i], "_", mc_tag, ".", ext)), mc_plots[[i]],
        width = figure_width, height = figure_height, units = "in", dpi = png_dpi, bg = "white")
    for (key in names(diagnostic_plots)) for (ext in c("pdf", "png"))
      ggsave(file.path(output_dir, paste0("amb_spec_sp500_ar1_rolling_diagnostic_n",
        key, "_b1.", ext)), diagnostic_plots[[key]], width = figure_width,
        height = diagnostic_height, units = "in", dpi = png_dpi, bg = "white")

    # export
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    for (i in seq_along(window_sizes)) {
      stem <- file.path(output_dir, paste0("amb_spec_sp500_ar1_w", figure_filename_windows[i]))
      for (ext in c("pdf", "png"))
        ggsave(paste0(stem, ".", ext), paper_plots[[i]],
          width = figure_width, height = figure_height, units = "in",
          dpi = png_dpi, bg = "white")
    }
    # Small presentation input: no observation-level data or session information.
    report_settings <- list(return_start = source_start_date, return_end = source_end_date,
      residual_start = start_date, residual_end = end_date,
      returns = nrow(available_returns), residuals = N, return_scale = 100,
      intercept = FALSE, global_variance = fitted_global_variance, seed = mc_seed,
      replications = B, envelope_level = envelope_level, quantile_type = 7,
      price_md5 = price_md5)
    figure_stems <- c(paste0("amb_spec_sp500_ar1_w", figure_filename_windows),
      paste0("amb_spec_sp500_ar1_mc_w", figure_filename_windows, "_", mc_tag),
      "amb_spec_sp500_ar1_rolling_diagnostic_n101_b1")
    saveRDS(list(settings = report_settings, window_design = window_design,
      variance_intervals = paper_variance_intervals,
      numerical_checks = lapply(analyses, validate_sequential_amb),
      mc_validation = mc_validation,
      cache_status = mc_cache_status[c("window_size", "requested", "reused", "simulated")],
      figures = file.path("figures", paste0(figure_stems, ".png"))),
      "results/log_return_report.rds")
    message("Log-return spectra complete: seven PDF/PNG pairs in figures/.")
  }
})
run_log_return_spectrum()
