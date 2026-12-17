# One case per delay of the family's density or distribution function

The delay's own Stan density or distribution function, in the family's
parameterisation, written in terms of the model's distributional
parameters on row `i`. The cases return the log density, or the log
distribution function.

## Usage

``` r
.edt_delay_density_cases(data, spec, what)
```

## Arguments

- data:

  An `epidist_tree_model`.

- spec:

  The model's parameters from
  [`.edt_dpar_spec()`](https://epidisttree.epinowcast.org/reference/dot-edt_dpar_spec.md).

- what:

  `"lpdf"` or `"lcdf"`.

## Value

Stan code as a string.
