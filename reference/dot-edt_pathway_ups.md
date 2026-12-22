# The upward pass of an individual under each possible pathway

The upward pass of an individual under each possible pathway

## Usage

``` r
.edt_pathway_ups(rw, paths)
```

## Arguments

- rw:

  Output of
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md).

- paths:

  Output of
  [`.edt_row_pathways()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pathways.md).

## Value

A list of the output of
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md)
for each pathway in `paths$set`.
