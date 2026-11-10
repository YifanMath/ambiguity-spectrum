# Ambiguity spectra: paper figure reproduction

Standalone R scripts reproduce eight normal and log-return spectrum figures
from the Amb operator paper and three two-point Dirac-family illustrations. Two optional R Markdown reports explain the methods and display saved
outputs. The original numerical methods, settings, supplied random draws, and
figure styling are retained. Neither the original project nor the paper's LaTeX
source is required to run this repository.

## Install and run

Install R and the analysis packages:

```r
install.packages(c("ggplot2", "patchwork"))
# Only for downloading prices:
install.packages(c("quantmod", "zoo"))
# Only for optional HTML reports:
install.packages(c("rmarkdown", "knitr"))
```

Run these commands from the repository root:

```sh
Rscript scripts/01_download_data.R
Rscript scripts/reproduce_all.R
Rscript scripts/validate.R
```

The downloader uses Yahoo Finance `^GSPC` **Close**, December 17, 1999 through
February 7, 2018 inclusive, and saves `data/sp500_ar1_prices.rds`. It checks dates,
positive finite prices, and a preceding close, and refuses to overwrite an
existing snapshot. Downloading is separate from all preprocessing and analysis.
An authorized original snapshot may instead be supplied at that location.
Fresh provider data may differ; see [data provenance and checksums](data/README.md).
The original snapshot MD5 is `5057a4618924efe7fddacfb3059ee815`.

Each analysis can also run independently:

```sh
Rscript scripts/plot_dirac_ambiguity_spectrum.R # No empirical data required
Rscript scripts/02_normal_spectrum.R     # No empirical data required
Rscript scripts/03_log_return_spectrum.R # Requires the saved price snapshot
```

`reproduce_all.R` runs all three analyses without downloading data or rendering HTML.
Scripts locate their repository from their own paths, so absolute script paths
also work from another working directory. Analysis requires neither Pandoc nor
report packages. Keep the supplied innovation matrix unchanged.

For optional reports, after analysis run R from the repository root:

```r
rmarkdown::render("normal_amb_spectrum.Rmd")
rmarkdown::render("log_return_amb_spectrum.Rmd")
```

Pandoc is required only for rendering (included with RStudio);
check `rmarkdown::pandoc_available()`. Rendering by absolute Rmd path also works;
do not override `knit_root_dir`. Reports read saved summary RDS files and PNGs
only. Missing outputs give the analysis command to run; knitting never downloads,
recomputes statistics, or exports figures.

## Structure and outputs

- `scripts/01_download_data.R`: explicit, optional price acquisition.
- `scripts/02_normal_spectrum.R`: normal expectations, checks, refinement and exports.
- `scripts/03_log_return_spectrum.R`: preprocessing, rolling spectra, simulation and exports.
- `scripts/plot_dirac_ambiguity_spectrum.R`: exact two-point Dirac spectra, checks and exports.
- `scripts/reproduce_all.R`: all three analyses; `scripts/validate.R`: normal/log-return checks.
- `R/`: reusable G-heat solver, Fourier, window, AR(1), and plotting helpers.
- `normal_amb_spectrum.Rmd`, `log_return_amb_spectrum.Rmd`: explanations and saved results.
- `data/`: supplied innovations and documentation; downloaded prices remain local.
- `figures/`: eleven generated PDF/PNG pairs (eight below and three in the Dirac section).
- `results/`: numerical caches, simulation checkpoints, CSV summaries, validation CSV,
  and small `normal_report.rds` / `log_return_report.rds` presentation summaries.

Prices, results, figures, HTML, and rendering-support folders are ignored by Git.
A clean run computes everything; compatible reruns reuse caches keyed to settings,
inputs and implementation code, independently of Rmd prose. Monte Carlo checkpoints
retain completed replications after interruption. Existing incompatible caches
are recomputed. A fresh run previously took about 51 seconds for normal calculations
and 28 minutes for empirical calculations; runtime depends on the machine.

## Figure-to-report mapping

All filenames below have both `.pdf` and `.png` extensions in `figures/`.
The legacy identifiers **w50/w100/w150 mean n=51/101/151**, respectively.
LaTeX labels are used because figure numbers may change as the paper evolves.

| Paper LaTeX label | Report | Output stem |
|---|---|---|
| `fig:amb-normal-expectation-strips` | normal | `normal_expectation_strips` |
| `fig:amb-spec-log-return` | log return | `amb_spec_sp500_ar1_w100` |
| `fig:amb-spec-log-return-sample` | log return | `amb_spec_sp500_ar1_mc_w100_B100_level95` |
| `fig:amb-log-return-rolling-construction` | log return | `amb_spec_sp500_ar1_rolling_diagnostic_n101_b1` |
| `fig:amb-spec-log-return-w50` | log return | `amb_spec_sp500_ar1_w50` |
| `fig:amb-spec-log-return-w150` | log return | `amb_spec_sp500_ar1_w150` |
| `fig:amb-spec-log-return-sample-w50` | log return | `amb_spec_sp500_ar1_mc_w50_B100_level95` |
| `fig:amb-spec-log-return-sample-w150` | log return | `amb_spec_sp500_ar1_mc_w150_B100_level95` |

Normal exports are 9 x 10 inches (PNG 180 dpi); spectrum comparisons are
10 x 4.5 inches (PNG 600 dpi); the diagnostic is 10 x 7.5 inches (PNG 600 dpi).
PDF metadata may differ between runs without changing the figure.

## Two-point Dirac-family spectra

Run `Rscript scripts/plot_dirac_ambiguity_spectrum.R` independently, without
price data, simulation draws, downloads, or report rendering. Computation and
validation use base R; plotting uses `ggplot2`, its dependency `gtable`, and
`grid` (included with R). The script reuses `normal_plot_theme()` from this
repository's `R/normal_ambiguity_functions.R`; no original-project files are needed.

For the family `{delta_a, delta_b}`, with `a < b`, expectations of a probe are
its two endpoint values. With `m = (a+b)/2` and `r = (b-a)/2`, the exact widths are

```text
C(t) = |cos(at) - cos(bt)| = 2 |sin(mt) sin(rt)|
S(t) = |sin(at) - sin(bt)| = 2 |cos(mt) sin(rt)|.
```

Defaults are supports `{-1, 2}` and `{-0.5, 2.5}`, each with `r = 1.5`.
Edit `dirac_configurations()` and `dirac_frequency_settings` near the top of
the script to change supports and grids. Each default grid has 2,001 points.
The three output stems in `figures/`, each exported as vector PDF and 600-dpi PNG, are:

| Output stem | Frequency interval | Size (inches) |
|---|---|---|
| `dirac_ambiguity_spectrum` | `[0, 20]`, four panels | 9 x 4.8 |
| `dirac_ambiguity_spectrum_overlay` | `[0, 20]`, overlaid probes | 9 x 5.2 |
| `dirac_ambiguity_spectrum_overlay_two_periods` | `[0, 4*pi]`, overlaid probes | 9 x 5.2 |

The shorter interval covers two periods of the paired spectra for the default
supports; this need not hold for edited supports. Overlay guides include zero
and mark the common zeros `t = k*pi/r`. The four-panel view hides guides by default.

Execution prints 18 identity checks on each grid and stops on failure. These
check factorizations, squared magnitude, the cosine-to-total squared ratio away
from common zeros, reflection, bounds, expectation widths, evenness, the origin,
and common zeros, with absolute tolerance `1e-10`. No validation files are written.
For calculation-only use, run R from the repository root:

```r
source("scripts/plot_dirac_ambiguity_spectrum.R") # Defines helpers; no exports
spectrum <- compute_dirac_ambiguity_spectrum()
validate_dirac_ambiguity_spectrum(spectrum)
```

This script is adapted from the original project's same-named R source, with
only command-line path handling and a documentation comment changed. The original
Dirac R Markdown note and interactive explorer are not required or included.

## Method and reproducibility notes

Normal variances are [0.5,1], with classical variance 1. G-normal expectations
use the original periodic explicit G-heat solver with separate positive/negative
probe solves, CFL 0.9, maximum spacing 0.025 and at least 128 nodes per period.
Selected refinements halve spacing and double node counts; differences are
numerical diagnostics, not certified error bounds.

Returns use Yahoo `^GSPC` Close, 100 times log differences, January 3, 2000 to
February 7, 2018 in return dates, and one full-sample AR(1) regression **without
intercept**. No residual centering is added. Expected residual count is 4,553.
Windows 51/101/151, step 1, give 4,503/4,453/4,403 complete windows. All spectra
use the observed global scale: `seq(0,6,0.1)/sd(residuals)`.

Simulations reuse the exact saved 100 x 4,553 standard-normal matrix (seed
metadata 20260916). Rolling sample variances are centered, use denominator n-1,
and are extended constantly at the endpoints. Gaussian draws are multiplied
by their square roots. Both benchmarks and all sizes use common innovations.
The envelopes are conditional pointwise 95% intervals using type-7 quantiles;
they omit estimation uncertainty and are not simultaneous confidence bands.

## Reference figures

The reproduction targets are the current intended assets:

- Normal illustration: `R-Amb_spectrum/figures/normal_expectation_strips`.
- All seven log-return figures: `R-Amb_spectrum/figures/paper/rolling_sim/`.

These original-project paths identify provenance only; they are not runtime
dependencies. The paper references the matching copies in `Figs/`, including all four
appendix figures. Older same-named files directly under `figures/paper/` are
not the reproduction targets.

The normal illustration uses three expectation rows and an overlaid bottom
ambiguity row. Its Classical lower line is displayed 0.015 below its true
value for separation; the actual bounds and ambiguity calculations are unchanged.
The current manuscript caption describes ambiguity strips below the expectation
panels; this package preserves the intended export with an overlaid bottom row.

## Validation

For normal and log-return outputs, after running their analysis scripts:

```sh
Rscript scripts/validate.R
```

Dirac checks run within the Dirac script as described above. `validate.R`
checks paper sample counts, preprocessing, rolling windows, theoretical
identities, scale profiles, exact innovation scaling, Monte Carlo bounds and
quantile ordering, and all eight PDF/PNG exports. Results are written to
`results/validation.csv`. To additionally compare numerical values against the
private original project, pass its path as the sole argument to `validate.R`.
That optional comparison is not needed to run this package.

The script refactor was validated from empty results directories against the
original snapshot: all 61 numerical checks passed, all eight PNGs matched
pixel-for-pixel, and PDF drawing content was unchanged. Both reports rendered
without altering numerical outputs; cached reruns reused every replication.
Author-facing validation evidence is kept outside this public repository.

Each report ends with an optional `session-info` chunk using `include=FALSE`.
It writes no files and does not appear in the knitted HTML. Run that chunk
interactively in RStudio to inspect your current R session. Full session
information is not saved in the normal calculation cache.

## Publication

Code and accompanying documentation are licensed under the [MIT License](LICENSE).
This license does not grant redistribution rights to Yahoo prices.
Yahoo price redistribution permission has not been established;
do not commit local inputs, generated reports, or observation-level derivatives.
