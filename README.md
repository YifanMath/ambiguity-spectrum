# Ambiguity spectra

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

Run all commands below from the repository root. For the full workflow, first
obtain the price input, either by supplying an authorized original snapshot at
`data/sp500_ar1_prices.rds` or by running the downloader (internet access required):

```sh
Rscript scripts/01_download_data.R
```

Skip this download if the snapshot is already present; the downloader refuses
to overwrite it. Then run all three analyses and check the normal/log-return outputs:

```sh
Rscript scripts/reproduce_all.R
Rscript scripts/validate.R
```

Individual analyses can also be run separately:

```sh
Rscript scripts/02_normal_spectrum.R           # No financial data required
Rscript scripts/03_log_return_spectrum.R       # Requires the price snapshot
Rscript scripts/plot_dirac_ambiguity_spectrum.R # Independent; no data inputs required
```

The Dirac script runs its own checks. The full workflow does not download data
or render reports. Empirical calculations can take tens of minutes; compatible
reruns reuse saved calculations and simulation checkpoints.

Optionally, after running the corresponding analyses, generate HTML reports in R:

```r
rmarkdown::render("normal_amb_spectrum.Rmd")
rmarkdown::render("log_return_amb_spectrum.Rmd")
```

Rendering requires Pandoc (bundled with RStudio). Reports display saved results
and figures without rerunning the analyses.

## Repository Structure

- [`scripts/`](scripts/): data acquisition, analysis, figure generation, and validation entry points listed above.
- [`R/`](R/): shared numerical and plotting functions.
- [`data/`](data/): supplied simulation draws and [data provenance documentation](data/README.md); prices must be obtained separately.
- `figures/` and `results/`: generated figures, numerical results, summaries, and caches; created by the analyses and excluded from Git.
- [`normal_amb_spectrum.Rmd`](normal_amb_spectrum.Rmd) and [`log_return_amb_spectrum.Rmd`](log_return_amb_spectrum.Rmd): supplementary methods and results reports.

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

## Reference and License

Accompanying paper: *Ambiguity operator under sublinear expectation*.
Code and documentation are distributed under the [MIT License](LICENSE).
This license does not grant redistribution rights to Yahoo Finance prices.
Redistribution permission has not been established; do not commit local price
inputs, generated reports, or observation-level derivatives.
