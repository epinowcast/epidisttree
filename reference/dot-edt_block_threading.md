# Threading that cuts the rows into whole blocks

Threading that cuts the rows into whole blocks

## Usage

``` r
.edt_block_threading(threads, blocks)
```

## Arguments

- threads:

  The `threads` argument, a number or a
  [`brms::threading()`](https://paulbuerkner.com/brms/reference/threading.html)
  object.

- blocks:

  The attribute `edt_blocks` of the data, the number of blocks and their
  size.

## Value

A
[`brms::threading()`](https://paulbuerkner.com/brms/reference/threading.html)
object whose grainsize is the block size and that uses the static
partitioner.
