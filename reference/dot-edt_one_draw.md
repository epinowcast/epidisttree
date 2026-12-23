# Give an unsampled fit one draw

Give an unsampled fit one draw

## Usage

``` r
.edt_one_draw(object, values, dims = lapply(values, function(x) integer(0)))
```

## Arguments

- object:

  An unsampled fit.

- values:

  The draw, one named value for each element.

- dims:

  Dimensions of the variables, by name, as in
  [`.edt_stan_dims()`](https://epidisttree.epinowcast.org/reference/dot-edt_stan_dims.md).
  By default each value is a scalar.

## Value

`object` with the draw.
