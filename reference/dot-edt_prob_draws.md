# Long draws of the error and missingness probabilities from a `brmsprep`

Long draws of the error and missingness probabilities from a `brmsprep`

## Usage

``` r
.edt_prob_draws(
  prep,
  data,
  index,
  rows,
  strata = NULL,
  dpars = c("perror", "pmiss")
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

- strata:

  `NULL` or a data frame with the strata columns of each row of `prep`,
  put first.

- dpars:

  The probabilities to return, `perror`, `pmiss` or both.

## Value

A data frame as returned by
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md).
