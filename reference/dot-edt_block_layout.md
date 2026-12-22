# Lay rows out in equal blocks

Adds the rows with no individual, the root window rows and padding rows
that hold nothing, to the end of each block, so every block has the same
number of rows and there is a power of two of them. The rows of a
stratum, which are also by block, stay contiguous. The padding rows have
`edt_unit` `-1` and no individuals, so they add nothing.

## Usage

``` r
.edt_block_layout(agg, n_real, block, nb)
```

## Arguments

- agg:

  The rows of the individuals, then the window rows.

- n_real:

  Number of rows of individuals.

- block:

  The block of each of those rows.

- nb:

  Number of blocks.

## Value

`agg` in block order, with the attribute `edt_blocks`, the number of
blocks and their size.
