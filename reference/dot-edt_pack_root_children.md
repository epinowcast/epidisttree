# Pack each pathway's children of the root with the events below them

Pack each pathway's children of the root with the events below them

## Usage

``` r
.edt_pack_root_children(below_root)
```

## Arguments

- below_root:

  The output of
  [`.edt_root_children()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_children.md).

## Value

An integer pathway by 2 by event array: `[g, 1, ]` is
`root_children[g, ]` and `[g, 2, ]` is `below[g, ]`.
