# Check that the main formula is not another delay's parameter

The left-hand side of the main formula is the first delay's `mu`. A
formula such as `bf(muhosp ~ x)` would put `x` on that `mu` and leave
`muhosp` as `~ 1`, so it is an error. A parameter of a later delay is a
family parameter followed by the delay's name. The parameter of another
delay takes its own formula, added with
[`brms::lf()`](https://paulbuerkner.com/brms/reference/brmsformula-helpers.html).

## Usage

``` r
.edt_check_main_formula(formula, delays)
```

## Arguments

- formula:

  The model's formula.

- delays:

  The `epidisttree_delays` object of the data.

## Value

`NULL`, invisibly. It aborts when the left-hand side names a parameter
of a delay after the first.
