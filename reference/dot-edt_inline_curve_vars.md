# Put the values of variables into the formulas of a smooth root curve

The curve's basis is built away from the user's environment, so a
variable such as `k` in `s(root_day, k = k)` would not be found there.
Numeric variables found in a formula's environment are replaced by their
values, other than those with the name of a parameter and those `brms`
looks up in `data2` (see
[`.edt_data2_names()`](https://epidisttree.epinowcast.org/reference/dot-edt_data2_names.md)).
As in R's own formulas, a column of the data goes before a number of the
same name, except in a setting of a smooth (see
[`.edt_put_settings()`](https://epidisttree.epinowcast.org/reference/dot-edt_put_settings.md)).
The `y` and `n` the model adds are not columns the user gave, so they do
not.

## Usage

``` r
.edt_inline_curve_vars(formula, data)
```

## Arguments

- formula:

  The model formula.

- data:

  The `epidist_tree_model` the formula is for.

## Value

The model formula with those variables replaced.
