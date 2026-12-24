# The log-likelihood of one person for moment matching

Moment matching asks for one row at a time. The model also reads the
rows of the root window and those of a person's other pathways, which
hold no people, so they are added.

## Usage

``` r
# S3 method for class 'epidisttree_person_fit'
log_lik(object, newdata, ...)
```

## Arguments

- object:

  The fit given to the `loo_moment_match()` method of `brms`.

- newdata:

  The person's row.

- ...:

  Arguments for
  [`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html).

## Value

A matrix with a row for each draw and one column.
