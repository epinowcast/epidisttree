# Add the nodes of the time within the day to a row's parameters

Only rows with an event that
[`.edt_scoped_events()`](https://epidisttree.epinowcast.org/reference/dot-edt_scoped_events.md)
integrates get them.

## Usage

``` r
.edt_node_pars(pars, prep, i, rw, g, cache = .edt_cache_of(prep))
```

## Arguments

- pars:

  Output of
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

- prep:

  A `brmsprep` object.

- i:

  The row whose parameters `pars` holds.

- rw:

  Output of
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md),
  for the row's dates and pathway.

- g:

  The pathway of `pars`.

- cache:

  An environment of delay pmfs, as for
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

## Value

`pars`, with `nodes` and `qspec` added where they apply.
