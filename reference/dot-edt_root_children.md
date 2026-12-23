# Children of the root of each pathway

Children of the root of each pathway

## Usage

``` r
.edt_root_children(st)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

A list of pathway by event matrices: `root_children`, the children of
the root in topological order padded with `0`, and `below`, the event
below each child of the root (`0` for none).
