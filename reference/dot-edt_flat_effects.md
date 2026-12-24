# The covariate effects on the offsets with a flat prior

The effects are the `class = "b"` coefficients that `brms` lists for
`pmiss`, `perror`, their offsets and the pathway probabilities, and for
the parameters of their non-linear formulas and of a non-linear root
curve. A prior on a coefficient or on every coefficient of its parameter
counts.

## Usage

``` r
.edt_flat_effects(data, formula, prior, data2 = NULL)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- prior:

  A `brmsprior`, or `NULL` for none.

- data2:

  The `data2` given to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html), or
  `NULL`.

## Value

The rows of
[`brms::default_prior()`](https://paulbuerkner.com/brms/reference/default_prior.html)
of the effects, as a data frame.
