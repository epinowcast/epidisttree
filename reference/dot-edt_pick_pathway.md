# Pathway of each draw of a row

Samples each draw's pathway from its posterior given the row's dates.

## Usage

``` r
.edt_pick_pathway(set, ups, lpp)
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

The position in `set` of each draw's pathway.
