# The default formula of the root curve

Eight basis functions, or one for each day of a shorter window, as a
thin plate spline cannot have more than there are days. There is no
penalty, so there is no standard deviation to estimate.

## Usage

``` r
.edt_default_lroot(W)
```

## Arguments

- W:

  The number of days in the root window.

## Value

The `lroot` formula.
