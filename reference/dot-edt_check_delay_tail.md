# Warn when a fitted delay has mass beyond its maximum delay

A delay is cut at its `max_delay`, and a recorded delay longer than that
is read as a wrong date. If the fitted delay puts more than 0.1% of its
mass beyond the maximum, the cut matters. The mass is that of the delay
at the posterior median of its parameters, and the largest over the rows
of the data.

## Usage

``` r
.edt_check_delay_tail(prep, tail = 0.001)
```

## Arguments

- prep:

  A `brmsprep` of an `epidisttree` fit.

- tail:

  The share of a delay's mass beyond its maximum above which to warn.

## Value

A `tibble`, invisibly, with one row per delay and columns `delay`,
`max_delay`, `beyond`, `.row` and `flagged`, as in
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md).
It warns for each delay with more mass beyond its maximum than `tail`.
