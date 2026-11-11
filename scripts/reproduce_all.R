# Run with source("scripts/reproduce_all.R") or Rscript scripts/reproduce_all.R.
# Only the named runner is retained in the caller; analysis variables stay local.
run_all <- local({
  entry_name <- "reproduce_all.R"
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
    if (!file.exists(file.path(root, "data/sp500_ar1_prices.rds")))
      stop('Missing price input. Run source("scripts/01_download_data.R") first. Normal and Dirac analyses can run separately.')
    for (script in c("plot_dirac_ambiguity_spectrum.R", "02_normal_spectrum.R", "03_log_return_spectrum.R")) {
      # Each entry invokes its named runner in an isolated environment in this R session.
      source(file.path(root, "scripts", script), local = new.env(parent = globalenv()))
    }
  }
})
run_all()
