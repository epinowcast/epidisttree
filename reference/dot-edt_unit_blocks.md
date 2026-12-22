# Blocks of whole individuals

With a row per pathway an individual's rows must be in one slice of
`reduce_sum`, which cuts its range by halving until a piece is no longer
than the grainsize. A range of a block size times a power of two, cut
with the block size as the grainsize, is cut into whole blocks. Each
individual is in one of `nb` blocks, a power of two.

## Usage

``` r
.edt_unit_blocks(agg, nb_max = 16L)
```

## Arguments

- agg:

  Aggregated model data with `edt_unit`.

- nb_max:

  Largest number of blocks.

## Value

A list with the `block` of each row and the number of blocks `nb`.
