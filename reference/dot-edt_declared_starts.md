# Keep the starts that the Stan code declares

Keep the starts that the Stan code declares

## Usage

``` r
.edt_declared_starts(
  starts,
  data,
  family,
  formula,
  model = .edt_brms_model(data, family, formula)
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

- model:

  Output of
  [`.edt_brms_model()`](https://epidisttree.epinowcast.org/reference/dot-edt_brms_model.md).

## Value

The elements of `starts` for which the Stan code has a parameter with
that name and length. `brms` starts the others.
