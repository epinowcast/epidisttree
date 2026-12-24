# Posterior probability of each pathway of a row

Proportional to the pathway's probability times the row's unnormalised
likelihood under it.

## Usage

``` r
.edt_pathway_weights(set, ups, lpp)
```

## Arguments

- set:

  The row's possible pathways.

- ups:

  The output of
  [`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md)
  for each pathway in `set`.

- lpp:

  A draw by pathway matrix of log pathway probabilities, or `NULL` with
  one pathway.

## Value

A matrix with a row for each draw and a column for each pathway in
`set`.
