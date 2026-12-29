# tvgc 1.1.2

## Changes that affect results

* The bootstrap windows now default to `window`, as in Shi, Hurn and Phillips (2020), instead of `6 * sizecontrol`. Critical values change when `window != 6 * sizecontrol`; use `boot_window = 6 * sizecontrol` to reproduce version 1.1.1. The Wald statistics are unchanged.

## Dating

* New function `tvgc_dates()` dates the episodes in which the Wald statistic exceeds the bootstrap critical value, with an optional minimum duration.

## Plotting

* `tvgc_plot()` shades episodes of a single observation and places the legend below the plot.

# tvgc 1.1.1

## Changes that affect results

* Bootstrap critical values are now independent of `cores`: each bootstrap replication of each tested variable uses its own seed derived from `seed`. For the same `seed`, critical values are numerically different from version 1.0.0. The Wald statistics are unchanged.
* The random number generator state of the caller is restored on exit.
* Bootstrap windows: every bootstrap window now has `6 * sizecontrol` regression observations, the same convention as the main stage. In version 1.0.0 the first `p + d` bootstrap windows were truncated, which made the critical values of the rolling and recursive schemes too low. The critical values increase, most for small `sizecontrol` and large `p + d`; the Wald statistics are unchanged.

## Changes that affect results (continued)

* The bootstrap series are now generated recursively from the null VAR(`p`) with the first `p` observations as initial values, as in the original paper. Earlier versions built them from fitted values with the observed regressors. Critical values change.
* Residuals are now drawn separately for each equation by default (as in the paper). New argument `resample = "joint"` keeps the previous joint row draw.

## New

* New argument `boot_window` (default `NULL`, equivalent to `6 * sizecontrol`): width of the bootstrap windows. With `boot_window = window` and `sizecontrol` equal to the number of windows, the critical values control the size over the whole sample.
* The default of `hc_type` is now `"HC0"` (White sandwich without degrees-of-freedom correction), as in Shi, Phillips & Hurn (2018). Previously it was `"HC3"`; use `hc_type = "HC3"` to reproduce earlier robust results. Statistics match `sandwich::vcovHC` to eight digits.
* Faster bootstrap when `robust = FALSE`: the window statistics are computed from cumulative cross-products. Critical values are unchanged (differences below 1e-12 in the checks made).
* Input validation with explicit error messages (non-numeric or date columns, missing values, fewer than two columns, constant or collinear series, invalid `p`, `d`, `window`, `sizecontrol`, `boot`, `cores`, `hc_type`).
* The result has class `"tvgc"` with `print()` and `summary()` methods; printing no longer happens inside `tvgc()`.
* New argument `verbose`.
* `tvgc_plot()`: the x axis is labelled "Observation" when no dates are given; smaller title.

## Documentation

* References corrected: the Stata implementation is Baum, Hurn, Lindsay and Otero (2022). The earlier citation of Otero and Smith (2021) is removed.
* Documented `Nt = T - window - p - d + 1`, the limits of `sizecontrol`, and that `exogen` and `season` are not supported.
* Documented that `sizecontrol` sets the period over which the size of the test is controlled, that `window` counts regression observations.
* `CITATION.cff` and README use DOI 10.5281/zenodo.20517146.
* Example script reads `money-income-data.rds` from the working directory.
