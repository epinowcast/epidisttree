# Set `adapt_delta` to 0.9 when the user has not

Used with the default dense metric. The `cmdstanr` backend takes
`adapt_delta` and the `rstan` backend takes it in `control`.

## Usage

``` r
.edt_default_adapt_delta(args)
```

## Arguments

- args:

  The arguments for
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).

## Value

`args` with `adapt_delta` set unless the user gave one.
