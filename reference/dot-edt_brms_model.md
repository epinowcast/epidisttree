# The model as `brms` writes it

Each part takes `brms` a while to make, so it is made when it is first
read and then kept.

## Usage

``` r
.edt_brms_model(data, family, formula, data2 = NULL, drop_unused_levels = TRUE)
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

- data2, drop_unused_levels:

  As given to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).

## Value

An environment with the Stan `code`, the Stan data as `sdata` and the
default `prior`.
