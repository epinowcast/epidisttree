# Empty a cache unless it holds the pmfs of this `prep`

The parameters and data of `prep` are compared by value, which is quick
for the same object. Without covariates the parameters of two sets of
rows can be the same.

## Usage

``` r
.edt_cache_sync(cache, prep)
```

## Arguments

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

- prep:

  A `brmsprep` object.

## Value

`cache`, invisibly.
