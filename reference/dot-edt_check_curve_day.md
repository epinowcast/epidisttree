# Check that the root curve changes over its window

Each curve is normalised over the window, so a formula that does not
read the day gives a flat curve whatever its terms are, and they have no
effect on the likelihood. `primary = "uniform"` is the same curve.

## Usage

``` r
.edt_check_curve_day(formula)
```

## Arguments

- formula:

  The model formula.

## Value

`NULL`, invisibly, or an error when neither the `lroot` formula nor one
it uses reads `root_day`.
