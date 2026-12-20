# The closed form's per-component indices as one array

The closed form's per-component indices as one array

## Usage

``` r
.edt_pack_cix(ix)
```

## Arguments

- ix:

  The output of
  [`.edt_data_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_data_index.md).

## Value

An integer matrix with a row for each component and, side by side,
`mpat` and the tables of the children of the root `kmsg` (together
columns 1 to 3 plus the `kmsg` columns), the root range (2 columns),
then the closed form columns `cfcol` (one per event).
