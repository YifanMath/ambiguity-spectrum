# Explicit optional acquisition. Run with Rscript from any working directory.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(arg) != 1L) stop("Run using Rscript scripts/01_download_data.R")
root <- dirname(dirname(normalizePath(sub("^--file=", "", arg))))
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
