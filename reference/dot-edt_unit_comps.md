# The components of an individual

The components of an individual

## Usage

``` r
.edt_unit_comps(prep, i, cache = .edt_cache_of(prep))
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  The row the individual is counted on.

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

## Value

A data frame with each component's `pathway`, whether it is `possible`,
and the `row` whose parameters it takes.
