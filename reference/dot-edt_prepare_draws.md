# Prepare draws for `newdata` without checking them

Prepare draws for `newdata` without checking them

## Usage

``` r
.edt_prepare_draws(object, newdata, ndraws = NULL, draw_ids = NULL, ...)
```

## Arguments

- object:

  A `brmsfit`.

- newdata:

  Data to predict for.

- ndraws:

  Number of draws, or `NULL` for all of them.

- draw_ids:

  Ids of the draws to use, or `NULL`.

- ...:

  Other arguments for
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html).

## Value

As
[`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md),
with `checks`, the last two checks of
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md).
