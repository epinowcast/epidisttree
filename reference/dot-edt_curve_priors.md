# Default priors of the root curve

Each curve is normalised over its window, so its level has no effect and
its intercept is fixed at zero. Smooths get the default prior on their
standard deviation. `brms` rejects a prior on a class the model lacks,
so each is set only when the `lroot` formula has it. A non-linear curve
has none, as only the user knows what its parameters are.

## Usage

``` r
.edt_curve_priors(formula, sds)
```

## Arguments

- formula:

  The model formula.

- sds:

  Prior on the smooths' standard deviation.

## Value

A list of `brmsprior` objects.
