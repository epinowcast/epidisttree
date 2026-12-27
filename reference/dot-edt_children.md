# Events of a pathway that start from an event

Events of a pathway that start from an event

## Usage

``` r
.edt_children(st, g, e)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- g:

  Pathway.

- e:

  An event.

## Value

Indices of the events whose parent is `e`.
