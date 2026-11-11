# Run with source("scripts/01_download_data.R") or Rscript scripts/01_download_data.R.
# Only the named runner is retained in the caller; analysis variables stay local.
run_download_data <- local({
  entry_name <- "01_download_data.R"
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
    file <- file.path(root, "data/sp500_ar1_prices.rds")
    if (file.exists(file)) stop("Price input already exists; preserve it or move it before downloading.")
    for (p in c("quantmod", "zoo")) if (!requireNamespace(p, quietly = TRUE))
      stop("Install the optional package: ", p)
    from <- as.Date("2000-01-03") - 17
    through <- as.Date("2018-02-07")
    raw <- quantmod::getSymbols("^GSPC", src = "yahoo", from = as.character(from),
      to = as.character(through + 1), auto.assign = FALSE)
    prices <- data.frame(date = as.Date(zoo::index(raw)), close = as.numeric(quantmod::Cl(raw)))
    stopifnot(nrow(prices) > 1L, inherits(prices$date, "Date"),
              min(prices$date) >= from, max(prices$date) <= through,
              as.Date("2000-01-03") %in% prices$date, through %in% prices$date,
              !anyNA(prices), all(is.finite(prices$close)), all(prices$close > 0),
              all(diff(prices$date) > 0), any(prices$date < as.Date("2000-01-03")),
              max(prices$date) >= through)
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(list(prices = prices, from = from, through = through,
      downloaded = Sys.time()), file)
    cat("Saved Close prices (not Adjusted). MD5:", unname(tools::md5sum(file)), "\n")
    cat("Fresh provider data may differ from the paper snapshot. See data/README.md.\n")
  }
})
run_download_data()
