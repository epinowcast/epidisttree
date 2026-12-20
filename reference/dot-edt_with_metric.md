# Set the metric in the arguments for the sampler

The `cmdstanr` backend takes `metric` and the `rstan` backend takes it
in `control`.

## Usage

``` r
.edt_with_metric(args, metric)
```

## Arguments

- args:

  The arguments for
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).

- metric:

  The metric, `"diag_e"`, `"dense_e"` or `"unit_e"`.

## Value

`args` with the metric set.
