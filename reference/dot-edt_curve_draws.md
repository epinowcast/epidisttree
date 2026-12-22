# The log root curves of every draw

Each curve is the `lroot` predictor on the rows that hold its days (see
[`.edt_window_days()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_days.md)),
normalised over the window by draw, as
[`.edt_root_curve()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_curve.md)
does for the R likelihood.

## Usage

``` r
.edt_curve_draws(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

A draw by day by curve array.
