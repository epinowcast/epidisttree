# The terms of one parameter's formula by type

The terms of one parameter's formula by type

## Usage

``` r
.edt_formula_parts(f)
```

## Arguments

- f:

  The formula of a parameter, such as `lroot ~ s(root_day)`.

## Value

The formula as
[`brms::brmsterms()`](https://paulbuerkner.com/brms/reference/brmsterms.html)
splits it. `fe` holds the fixed effects. `sm`, `re`, `sp` and `gp` are
there only with smooths, group effects, special effects such as `mo()`,
and Gaussian processes.
