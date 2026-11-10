# Analysis only: acquire data separately; reports are optional.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run using Rscript scripts/reproduce_all.R")
root <- dirname(dirname(normalizePath(sub("^--file=", "", arg))))
if (!file.exists(file.path(root, "data/sp500_ar1_prices.rds")))
  stop("Missing price input. Run Rscript scripts/01_download_data.R first. Normal and Dirac analyses can run separately.")
for (script in c("plot_dirac_ambiguity_spectrum.R", "02_normal_spectrum.R", "03_log_return_spectrum.R")) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
    shQuote(file.path(root, "scripts", script)))
  if (status != 0L) stop(script, " failed (exit ", status, ").")
}
