# An individual's row under each pathway, with the fit's nodes

An individual's row under each pathway, with the fit's nodes

## Usage

``` r
.edt_node_pathways(rw, prep, cache = .edt_cache_of(prep), sides = 2L)
```

## Arguments

- rw:

  The individual's row, from
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md).

- prep:

  A `brmsprep` object.

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

- sides:

  As in
  [`.edt_within_day_events()`](https://epidisttree.epinowcast.org/reference/dot-edt_within_day_events.md).

## Value

As
[`.edt_row_pathways()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pathways.md).
The possible pathways have the nodes of
[`.edt_node_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_node_pars.md).
