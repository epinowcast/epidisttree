# Prior medians of the delay intercepts that start a `epidisttree` fit

From the prior the fit uses, which the formula's family keeps. An
intercept without a normal or Student t prior that R can evaluate is
left out, as is one with a start out of bounds (see
[`.edt_start_bounds()`](https://epidisttree.epinowcast.org/reference/dot-edt_start_bounds.md)).

## Usage

``` r
.edt_init_delays(data, family, formula)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

## Value

A list with the `median` of each intercept, named as in the Stan code,
and the `spread`, how far from it the first and last chains start. It is
half a standard deviation for a normal prior, and at most `0.5`.
