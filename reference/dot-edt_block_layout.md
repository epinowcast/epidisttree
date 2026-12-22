# Lay rows out in equal blocks

Adds the rows with no individual, the root window rows and padding rows
that hold nothing, to the end of each block, so every block has the same
number of rows and there is a power of two of them. The rows of a
stratum, which are also by block, stay contiguous. The padding rows have
`edt_unit` `-1` and no individuals, so they add nothing.

## Usage

``` r
.edt_block_layout(agg, block, nb)
```

## Arguments

- agg:

  The rows of the individuals, then the window rows.

- block:

  The block of each row of individuals.

- nb:

  Number of blocks.

## Value

A list with the `rows` in block order and the `size` of each block.
