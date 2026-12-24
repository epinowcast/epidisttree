# Rows with no individuals left out of `log_lik`, `posterior_predict` and `pp_check`

Rows whose weight `n` is zero hold no individuals. They are the rows of
the root window (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md))
and, when a parameter uses a covariate derived from the pathway, each
individual's rows for its other pathways (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).
Each individual's likelihood sits on its row with `n > 0`. `epidist`
leaves the rows this method returns out of
[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
[`brms::posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
and
[`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
on a fit.

## Usage

``` r
# S3 method for class 'epidisttree_family'
epidist_excluded_rows(family, data, ...)
```

## Arguments

- family:

  The family of the fit.

- data:

  The data of the fit, or new data.

- ...:

  Unused.

## Value

The rows of `data` whose weight `n` is zero: the root window rows and
each individual's other pathway rows. None when `data` has no `n`.
