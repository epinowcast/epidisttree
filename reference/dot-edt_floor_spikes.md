# A belief that is one value on every day but a few

A belief that is one value on every day but a few

## Usage

``` r
.edt_floor_spikes(b, n_s, n, max_days = 3L)
```

## Arguments

- b:

  Draw by day matrix.

- n_s, n:

  Its dimensions.

- max_days:

  Most days that may differ.

## Value

`NULL`, or a list with the `floor` of each draw and the `days` that
differ from it for some draw, none of them below it.
