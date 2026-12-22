# Events on the path from an event up to the root

Events on the path from an event up to the root

## Usage

``` r
.edt_path_up(st, g, e)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- g:

  The pathway.

- e:

  The event, or `0` for none.

## Value

Event indices, from `e` to the root, or none when `e` is `0`.
