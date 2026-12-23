# Join a prior given to `update()` to the priors of the fit

`brms` keeps only the priors the user has set, so without the others the
model's defaults would be lost. `brms` leaves out the priors of terms
that a new formula does not have. It also keeps only the first prior
written as Stan code, so more than one is an error.

## Usage

``` r
.edt_keep_priors(prior, old)
```

## Arguments

- prior:

  The new `brmsprior`.

- old:

  The prior of the fit, a `brmsprior`, or `NULL` when it is not known.

## Value

A `brmsprior` with `prior` and the rows of `old` for other parameters.
