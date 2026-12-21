# Columns the `epidisttree` model passes to Stan

Their order is the order of the `vint` variables in the model. The last
days and the possible pathways of each row are kept with the data but
not passed to the likelihood.

## Usage

``` r
.edt_vint_cols(st)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

Character vector of column names.
