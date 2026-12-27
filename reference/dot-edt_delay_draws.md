# Long draws of each delay from a `brmsprep`

Long draws of each delay from a `brmsprep`

## Usage

``` r
.edt_delay_draws(
  prep,
  data,
  index,
  rows,
  probs = NULL,
  strata = NULL,
  summarise = TRUE,
  ...
)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The `epidist_tree_model` behind it.

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md)
  for the draws in `prep`.

- rows:

  Rows of `prep` to use.

- probs:

  Optional quantiles, as in
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md).

- strata:

  `NULL` or a data frame with the strata columns of each row of `prep`,
  put first.

- summarise:

  Whether to add each delay's summaries.

- ...:

  Other arguments for
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
  such as `method` and `nsim`, which keep its defaults when not given.

## Value

An `epidisttree_delay_draws` object, as returned by
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
or by
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
when `summarise` is `FALSE`.
