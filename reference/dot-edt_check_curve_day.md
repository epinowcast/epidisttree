# Check that the root curve changes over its window

Each curve is normalised over the window, so a formula that does not
read the day gives a flat curve whatever its terms are, and the data say
nothing about them. `primary = "uniform"` is the same curve.

## Usage

``` r
.edt_check_curve_day(forms)
```

## Arguments

- forms:

  The named formulas of a model, its `pforms`.

## Value

`NULL`, invisibly, or an error when neither the `lroot` formula nor one
it uses reads `root_day`.
