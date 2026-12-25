# Put intercept priors where the formula has its intercepts

`brms` has no `Intercept` class for a formula with `center = FALSE`. Its
intercept is the coefficient named `Intercept`. As
[`epidist::epidist_prior()`](https://epidist.epinowcast.org/reference/epidist_prior.html)
does for a first fit, this moves the priors of such intercepts to that
coefficient.

## Usage

``` r
.edt_place_intercepts(prior, known)
```

## Arguments

- prior:

  The model's `brmsprior`.

- known:

  The priors of the formula, from
  [`brms::default_prior()`](https://paulbuerkner.com/brms/reference/default_prior.html).

## Value

`prior`, with the class and coefficient of its intercepts as in `known`.
