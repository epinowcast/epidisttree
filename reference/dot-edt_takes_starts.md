# Whether the algorithm takes starting values for each chain

Pathfinder takes them for each path. Variational inference and the
Laplace method take a single start, which is left to `brms`.

## Usage

``` r
.edt_takes_starts(args)
```

## Arguments

- args:

  The arguments for
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).

## Value

`TRUE` or `FALSE`.
