# `loo()` or `waic()` of a fit by person

`loo()` or `waic()` of a fit by person

## Usage

``` r
.edt_loo_people(x, what, ..., newdata = NULL, stored = TRUE)
```

## Arguments

- x:

  A fit of an `epidisttree` model.

- what:

  `"loo"` or `"waic"`.

- ...:

  Arguments for the method of `brms` fits.

- newdata:

  Rows to use in place of those of the fit, or `NULL`.

- stored:

  Whether to return the object that
  [`brms::add_criterion()`](https://paulbuerkner.com/brms/reference/add_criterion.html)
  kept with the fit, when there is one and no other arguments are given.

## Value

A `loo` object with a value for each person.
