# Streamed summary of the true dates of each individual

Summarises the same samples as
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
one row at a time, without building the long draws. This keeps it fast
and small for large line lists.

## Usage

``` r
.edt_date_summary(
  object,
  newdata = NULL,
  ndraws = NULL,
  thresholds = c(0.05, 0.5, 0.95),
  ...
)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

- newdata:

  The individuals, an `epidist_tree_model` from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  with one row per individual. `NULL`, the default, uses the data the
  model was fitted to. These are aggregated to unique patterns of
  recorded dates, so each row is expanded to one individual per count,
  numbered in order.

- ndraws:

  Number of posterior draws. `NULL`, the default, uses all of them, as
  in `epidist`. The time taken and the size of the output grow with the
  number of draws times the number of individuals, so give a smaller
  number for a large line list. With a subset, `.chain` and `.iteration`
  are `NA`, as in `tidybayes`.

- thresholds:

  Posterior error probabilities above which a recorded date is a
  possible, likely and highly likely error, as in `chronofix`.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A data frame as returned by
[`.edt_summarise_draws()`](https://epidisttree.epinowcast.org/reference/dot-edt_summarise_draws.md).
