# Ambiguity spectrum

## Overview

This repository contains R code accompanying *Ambiguity operator under sublinear
expectation*. The ambiguity operator measures the difference between upper and
lower expectations; the numerical illustrations examine this difference for
cosine and sine test functions across frequencies.

The code reproduces illustrations for:

- **Normal models:** classical normal, families of normal distributions, and G-normal expectations.
- **S&P 500 log returns:** rolling ambiguity spectra, normal-model comparisons, and Monte Carlo envelopes.
- **Two-point Dirac families:** ambiguity spectra for families of two point masses.

The repository runs independently of the paper's LaTeX source.

## Getting Started

Install R, then install the required analysis packages in R:

```r
install.packages(c("ggplot2", "patchwork"))
install.packages(c("quantmod", "zoo"))   # Only for downloading financial data
install.packages(c("rmarkdown", "knitr")) # Only for optional HTML reports
```

Open `R-Amb_spectrum-share.Rproj` in RStudio, then run the commands below
in the **R Console** from the project root. You can also open any entry script
and click **Source**. Source the whole script rather than running selected lines.
Each entry executes its named runner; temporary calculation variables remain
local and the original working directory is restored, including after errors.
Sourcing uses the R installation already running in RStudio, avoiding terminal
PATH selection of a different installation such as Anaconda's R.

For the full workflow, first obtain the price input, either by supplying an
authorized original snapshot at `data/sp500_ar1_prices.rds` or explicitly running
the downloader (internet access required):

```r
source("scripts/01_download_data.R")
```

Skip this download if the snapshot is already present; the downloader refuses
to overwrite it. Then run all three analyses and check the normal/log-return outputs:

```r
source("scripts/reproduce_all.R")
source("scripts/validate.R")
```

Individual analyses can also be run separately:

```r
source("scripts/02_normal_spectrum.R")           # No financial data required
source("scripts/03_log_return_spectrum.R")       # Requires the price snapshot
source("scripts/plot_dirac_ambiguity_spectrum.R") # No data inputs required
```

The full workflow calls the three analysis runners sequentially in the same R
session, stopping on failure. Entry scripts can also be sourced by absolute path
from another working directory. Shared files under `R/` define helpers without
starting analyses; in particular, source `R/dirac_ambiguity_functions.R` when
only the Dirac helpers are needed.

After sourcing an entry script, its runner remains available as
`run_download_data()`, `run_normal_spectrum()`, `run_log_return_spectrum()`,
`run_dirac_spectrum()`, `run_all()`, or `run_validation()` respectively.
Each accepts an optional `root` argument, defaulting to its own project.
For optional comparison against the original private project, use
`run_validation(original = "/absolute/path/to/original/R-Amb_spectrum")`.
Ordinary sourcing ignores unrelated command-line arguments of the parent session.

### Optional terminal workflow

Terminal execution remains supported. From the project root:

```sh
Rscript scripts/01_download_data.R  # Only if prices are absent
Rscript scripts/reproduce_all.R
Rscript scripts/validate.R
```

Individual entry scripts also accept `Rscript`; validation optionally accepts the
original project directory as a trailing argument. If terminal `Rscript` selects
a different or broken R installation, use RStudio's Console or the full path to
the working `Rscript`. In the working R session,
`file.path(R.home("bin"), "Rscript")` gives that executable
(use `"Rscript.exe"` on Windows).

The Dirac script runs its own checks. The full workflow does not download data
or render reports. Empirical calculations can take tens of minutes; compatible
reruns reuse saved calculations and simulation checkpoints. Changes to entry
scripts or numerical helper source hashes invalidate the relevant caches; the
first run after this refactor may recompute results.

Optionally, after running the corresponding analyses, generate HTML reports in R:

```r
rmarkdown::render("normal_amb_spectrum.Rmd")
rmarkdown::render("log_return_amb_spectrum.Rmd")
```

Rendering requires Pandoc (bundled with RStudio). Reports display saved results
and figures without rerunning the analyses.

The short Dirac notebook instead **sources the Dirac script during knitting**
in an isolated environment in the current R session,
checks the exact formulas numerically, and then embeds the generated two-period
figure. No prior analysis or financial data are required:

```r
rmarkdown::render("dirac_amb_spectrum.Rmd")
```

It displays the spectra on `[0, 4*pi]` for supports `{-1, 2}` and `{-0.5, 2.5}`.
The two-period exports are
`figures/dirac_ambiguity_spectrum_overlay_two_periods.pdf` and `.png`
(9 by 5.2 inches; vector PDF and 600-dpi PNG). The script also retains its
four-panel and full-range overlay exports. Script failure stops knitting before
any figure is embedded.

Plotting runners and shared plotting files load `ggplot2` with a checked
`require()` call; the normal plotting script also loads `patchwork`. Notebooks
load `knitr` in setup. Frequently used functions are called without package
prefixes; occasional utilities retain explicit namespaces. The Dirac notebook
requires `ggplot2`, `rmarkdown`, `knitr`, and Pandoc; its plotting utilities use
`grid` (included with R) and `gtable` (a dependency of `ggplot2`).

## Repository Structure

- [`scripts/`](scripts/): data acquisition, analysis, figure generation, and validation entry points listed above.
- [`R/`](R/): shared numerical and plotting functions.
- [`data/`](data/): supplied simulation draws and [data provenance documentation](data/README.md); prices must be obtained separately.
- `figures/` and `results/`: generated figures, numerical results, summaries, and caches; created by the analyses and excluded from Git.
- [`normal_amb_spectrum.Rmd`](normal_amb_spectrum.Rmd) and [`log_return_amb_spectrum.Rmd`](log_return_amb_spectrum.Rmd): supplementary methods and results reports.
- [`dirac_amb_spectrum.Rmd`](dirac_amb_spectrum.Rmd): short mathematical explanation and two-period figure, regenerated during knitting.

## Reproducibility Notes

The empirical analysis uses Yahoo Finance S&P 500 (`^GSPC`) **Close**, not Adjusted,
prices, with return dates from January 3, 2000 through February 7, 2018.
Prices are not distributed. Fresh downloads may differ because of provider
revisions or availability; exact reproduction of the paper's empirical results
requires the original authorized snapshot. Validation assumes the paper's sample
counts, so changed coverage may prevent analysis or validation from completing.

Keep the supplied simulation draws unchanged: regenerating them from the recorded
seed alone does not reproduce the saved matrix. See [data/README.md](data/README.md)
for the input format, acquisition details, checksums, and simulation provenance.

## Workflow checks

From the project root, `source("tests/source_workflow.R")` runs offline checks
for sourcing, path handling, working-directory restoration, overwrite protection,
and orchestration. It uses a mocked price provider and a temporary project copy;
it does not download market data. Run `source("scripts/validate.R")` separately
to check generated numerical results.

## Reference and License

Accompanying paper: *Ambiguity operator under sublinear expectation*.
Code and documentation are distributed under the [MIT License](LICENSE).
This license does not grant redistribution rights to Yahoo Finance prices.
Redistribution permission has not been established; do not commit local price
inputs, generated reports, or observation-level derivatives.
