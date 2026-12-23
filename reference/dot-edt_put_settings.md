# Put values into the settings of the smooths of a formula

The settings of `s()`, `t2()` and `gp()` are their named arguments other
than `by`, such as `k` and `m`. They are never read from the data.

## Usage

``` r
.edt_put_settings(expr, vals)
```

## Arguments

- expr:

  A formula or a call in one.

- vals:

  A named list of values.

## Value

`expr` with the values in place of their names in the settings.
