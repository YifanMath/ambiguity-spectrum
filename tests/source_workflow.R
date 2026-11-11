# Run from the project root with Rscript tests/source_workflow.R.
# Offline integration checks: all generated inputs/outputs stay in a temporary copy.
local({
  root <- normalizePath('.')
  stopifnot(file.exists(file.path(root, 'R/workflow.R')))
  fixture <- tempfile('amb workflow ')
  dir.create(fixture)
  fixture <- normalizePath(fixture)
  for (folder in c('R', 'scripts'))
    stopifnot(file.copy(file.path(root, folder), fixture, recursive = TRUE))
  file.copy(file.path(root, 'README.md'), fixture)
  dir.create(file.path(fixture, 'data'))
  wd <- getwd()
  expect_error <- function(expr, text) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(err, 'error'), grepl(text, conditionMessage(err), fixed = TRUE),
              identical(getwd(), wd))
  }
  # Replace only the external provider in this test process; use the real downloader.
  stopifnot(requireNamespace('quantmod', quietly = TRUE), requireNamespace('xts', quietly = TRUE))
  ns <- asNamespace('quantmod')
  original <- get('getSymbols', ns)
  replacement <- function(Symbols, src, from, to, auto.assign) {
    stopifnot(Symbols == '^GSPC', src == 'yahoo', !auto.assign,
              from == '1999-12-17', to == '2018-02-08')
    days <- seq(as.Date(from), as.Date(to) - 1L, by = 'day')
    xts::xts(matrix(seq_along(days) + 100, ncol = 1,
                    dimnames = list(NULL, 'GSPC.Close')), order.by = days)
  }
  unlockBinding('getSymbols', ns); assign('getSymbols', replacement, ns); lockBinding('getSymbols', ns)
  on.exit({unlockBinding('getSymbols', ns); assign('getSymbols', original, ns); lockBinding('getSymbols', ns)}, add = TRUE)
  env <- new.env(parent = globalenv())
  source(file.path(fixture, 'scripts/01_download_data.R'), local = env)
  stopifnot(identical(getwd(), wd), identical(ls(env), 'run_download_data'))
  price <- file.path(fixture, 'data/sp500_ar1_prices.rds')
  stopifnot(file.exists(price), nrow(readRDS(price)$prices) > 1L)
  hash <- tools::md5sum(price)
  expect_error(source(file.path(fixture, 'scripts/01_download_data.R'), local = env), 'Price input already exists')
  stopifnot(identical(hash, tools::md5sum(price)))
  # Relative path with chdir, absolute paths with spaces, and nested source calls.
  setwd(fixture)
  err <- tryCatch(source('scripts/01_download_data.R', local = env, chdir = TRUE), error = identity)
  stopifnot(grepl('Price input already exists', conditionMessage(err)), identical(getwd(), fixture))
  setwd(wd)
  outer <- file.path(fixture, 'outer.R')
  writeLines(sprintf('source(%s, local = TRUE)', deparse(file.path(fixture, 'scripts/01_download_data.R'))), outer)
  expect_error(source(outer, local = new.env()), 'Price input already exists')
  # Early failure after changing directories restores the caller's directory.
  expect_error(source(file.path(fixture, 'scripts/validate.R'), local = new.env()), 'Missing analysis outputs')
  # Validate root fallback for execution that has no source() frame.
  setwd(fixture)
  err <- tryCatch(sys.source('scripts/01_download_data.R', envir = new.env()), error = identity)
  stopifnot(grepl('Price input already exists', conditionMessage(err)), identical(getwd(), fixture))
  setwd(wd)
  # A parent Rscript argument must never be interpreted as validation's original path.
  writeLines(sprintf('source(%s)', deparse(file.path(fixture, 'scripts/validate.R'))), outer)
  output <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'),
    c(shQuote(outer), 'unrelated-parent-argument'), stdout = TRUE, stderr = TRUE))
  stopifnot(any(grepl('Missing analysis outputs', output)), !any(grepl('mustWork', output)))
  # The full workflow runs stages in order in this R process and stops on failure.
  stages <- c('plot_dirac_ambiguity_spectrum.R', '02_normal_spectrum.R', '03_log_return_spectrum.R')
  for (i in seq_along(stages)) writeLines(sprintf(
    'cat("%s", file = "stage-order", append = TRUE); stopifnot(Sys.getpid() == %d)',
    i, Sys.getpid()), file.path(fixture, 'scripts', stages[i]))
  source(file.path(fixture, 'scripts/reproduce_all.R'), local = new.env())
  stopifnot(readChar(file.path(fixture, 'stage-order'), 3L) == '123', identical(getwd(), wd))
  writeLines('stop("fixture stage failure")', file.path(fixture, 'scripts', stages[2]))
  expect_error(source(file.path(fixture, 'scripts/reproduce_all.R'), local = new.env()), 'fixture stage failure')
  stopifnot(readChar(file.path(fixture, 'stage-order'), 4L) == '1231')
  # Terminal entry retains the same no-overwrite guard, including quoted paths.
  output <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'),
    shQuote(file.path(fixture, 'scripts/01_download_data.R')), stdout = TRUE, stderr = TRUE))
  if (!any(grepl('Price input already exists', output))) stop(paste(output, collapse = '\n'))
  cat('Offline sourcing, download fixture, no-overwrite, path, isolation, orchestration, and terminal checks passed.\n')
})
