# Add the nodes of the time within the day to a row's parameters

Only rows with an event that
[`.edt_within_day_events()`](https://epidisttree.epinowcast.org/reference/dot-edt_within_day_events.md)
integrates get them. The number of nodes is the `quad_nodes` of the fit,
or that of `.edt_latent_nodes` for a latent time model.

## Usage

``` r
.edt_node_pars(rw, prep, cache = .edt_cache_of(prep), sides = 2L)
```

## Arguments

- rw:

  A row, from
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md)
  or
  [`.edt_row_pathways()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pathways.md).

- prep:

  A `brmsprep` object.

- cache:

  An environment of delay pmfs, as for
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

- sides:

  As in
  [`.edt_within_day_events()`](https://epidisttree.epinowcast.org/reference/dot-edt_within_day_events.md).

## Value

`rw`, with `nodes` and `qspec` added to its parameters where they apply.
