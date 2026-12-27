# One case per delay of `epidisttree_delay_pmf_k()`

Each delay's `primarycensored` parameters, which may be a different
parameterisation from the family's own Stan density, as for the Stacy
form of gengamma, written in terms of the model's distributional
parameters on row `i`.

## Usage

``` r
.edt_delay_pmf_cases(data, spec, kernel = FALSE)
```

## Arguments

- data:

  An `epidist_tree_model`.

- spec:

  The model's parameters from
  [`.edt_dpar_spec()`](https://epidisttree.epinowcast.org/reference/dot-edt_dpar_spec.md).

- kernel:

  Whether to write the cases of `epidisttree_delay_kernel_k()`, for
  events at nodes within the day.

## Value

Stan code as a string.
