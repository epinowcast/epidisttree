# Draw one value by its weight

Draw one value by its weight

## Usage

``` r
.edt_draw_one(w)
```

## Arguments

- w:

  Weights. Rounding can leave the probability of a delay to a node just
  below zero, which counts as zero.

## Value

The index drawn, or `NA` when every weight is zero.
