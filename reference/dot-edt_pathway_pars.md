# The parameters of an individual under each pathway

The parameters of an individual under each pathway

## Usage

``` r
.edt_pathway_pars(prep, comps, rw, cache = .edt_cache_of(prep), nodes = FALSE)
```

## Arguments

- prep:

  A `brmsprep` object.

- comps:

  Output of
  [`.edt_unit_comps()`](https://epidisttree.epinowcast.org/reference/dot-edt_unit_comps.md).

- rw:

  Output of
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md)
  for the individual's row.

- cache:

  An environment of delay pmfs, as for
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

- nodes:

  Whether to add the nodes of the time within the day (see
  [`.edt_node_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_node_pars.md)).

## Value

A list with the parameters under each pathway, those of the individual's
own row for pathways without a component.
