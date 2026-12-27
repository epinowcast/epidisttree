# Warn when a fit's error kernel may be cut by its reach

The reach is set before fitting from the prior on each kernel's scale
(see
[`.edt_error_reach()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_reach.md)).
If the posterior puts the scale higher, the kernel the fit used was cut
short of where it would fall below 1% of its peak.

## Usage

``` r
.edt_check_reach(prep)
```

## Arguments

- prep:

  A `brmsprep` of an `epidisttree` fit.

## Value

A `tibble`, invisibly, with one row per kernel and columns `parameter`,
`reach`, `needed` and `flagged`, as in
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md).
It warns when the 99th percentile of a kernel's posterior scale needs a
longer reach than the fit used.
