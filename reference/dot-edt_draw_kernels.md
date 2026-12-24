# The delay probabilities that dates are drawn with

The delay probabilities that dates are drawn with

## Usage

``` r
.edt_draw_kernels(rw, up)
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

- up:

  Output of
  [`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md).

## Value

A list with the output of
[`.edt_kernel_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_of.md)
for the delay into each event, `NULL` for the root and events outside
the pathway.
