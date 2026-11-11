# Run with source("scripts/plot_dirac_ambiguity_spectrum.R") or Rscript scripts/plot_dirac_ambiguity_spectrum.R.
# Only the named runner is retained in the caller; analysis variables stay local.
run_dirac_spectrum <- local({
  entry_name <- "plot_dirac_ambiguity_spectrum.R"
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
    source("R/dirac_ambiguity_functions.R", local = TRUE)
    data <- compute_dirac_ambiguity_spectrum()
    print(validate_dirac_ambiguity_spectrum(data), row.names = FALSE)
    export_dirac_ambiguity_spectrum(plot_dirac_ambiguity_spectrum(data))
    export_dirac_ambiguity_spectrum(plot_dirac_ambiguity_spectrum_overlay(data),
      height = 5.2, stem = "dirac_ambiguity_spectrum_overlay")
    short_grid <- with(dirac_frequency_settings,
      seq(t_min, short_t_max, length.out = n_t))
    short_data <- compute_dirac_ambiguity_spectrum(t = short_grid)
    print(validate_dirac_ambiguity_spectrum(short_data), row.names = FALSE)
    export_dirac_ambiguity_spectrum(plot_dirac_ambiguity_spectrum_overlay(short_data),
      height = 5.2, stem = "dirac_ambiguity_spectrum_overlay_two_periods")
  }
})
run_dirac_spectrum()
