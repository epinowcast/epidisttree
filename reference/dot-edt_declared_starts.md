# Keep the starts that the Stan code declares

Keep the starts that the Stan code declares

## Usage

``` r
.edt_declared_starts(
  starts,
  data,
  family,
  formula,
  data2 = NULL,
  sdata = brms::make_standata(formula, data = data, family = family, data2 = data2)
)
```

## Arguments

- starts:

  A list of starts, named as in the Stan code, each with a `median`.

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

- data2:

  The `data2` given to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html), or
  `NULL`.

- sdata:

  The Stan data of the model.

## Value

The elements of `starts` for which the Stan code has a parameter with
that name and length. `brms` starts the others.
