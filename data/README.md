# Data inputs

## Supplied innovations

`standard_normal_B100_N4553_seed20260916.rds` contains a list with numeric
matrix `Z` (100 replications in rows, 4,553 observations in columns) and
`settings` recording B, N, seed 20260916, and RNG kinds Mersenne-Twister,
Inversion, Rejection. Use these saved draws unchanged. The matrix was extended
from 4,500 columns by preserving those draws and appending 53 draws per row
from the continued stream. Resetting the seed and generating a fresh matrix
of the final dimensions does not reproduce this history.

Innovation file MD5: `d0f0ae457a7ea346d49b99c10b08ae83`.

## Price input (not distributed)

The source is Yahoo Finance's S&P 500 index (`^GSPC`), **Close**, not Adjusted,
acquired with `quantmod::getSymbols()`. Redistribution permission has not been
established; neither the saved prices nor observation-level derivatives are
included. The Git ignore rules exclude local prices and all generated results.

For exact paper reproduction, supply the original authorized snapshot locally
as `data/sp500_ar1_prices.rds`. Its MD5 is
`5057a4618924efe7fddacfb3059ee815`.

Alternatively, install `quantmod` and `zoo`, then explicitly run:

```r
source("scripts/01_download_data.R")
```

Run this in the RStudio Console with the project open, or open the script and
click **Source**. Terminal execution with `Rscript scripts/01_download_data.R`
is also supported. Sourcing uses the current R installation and restores the
working directory afterward.

The acquisition script never overwrites an existing input. It downloads from
December 17, 1999 through February 7, 2018, retaining a close before January 3,
2000. The selected **return dates** are January 3, 2000 through February 7,
2018 inclusive. Use consecutive trading observations without interpolation.
Fresh downloads may differ because of provider revisions or availability;
exact reproduction requires the original snapshot. No alternate ticker,
Adjusted prices, shortened sample, or newly drawn innovations are substituted.

The RDS must contain a list with:

- `prices`: data frame with `date` (R Date) and positive finite numeric `close`,
  in strictly increasing order, without missing or duplicated dates;
- `from`, `through`: Date values recording coverage, with `from` before the
  requested start and `through` at least the requested end;
- `downloaded`: acquisition timestamp (provenance).

The original file additionally contains a `raw` xts object; it is not needed
for the calculations. The paper baseline gives 4,554 selected returns and
4,553 AR(1) residuals dated January 4, 2000 through February 7, 2018.
The report records the actual input checksum and prints fitted quantities.
`validate.R` checks the original paper counts and all numerical invariants.
