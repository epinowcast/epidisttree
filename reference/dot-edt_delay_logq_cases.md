# The family's closed form quantile or starting point for it

One case per delay of the log of its lag at a probability `P`, with
`lP = log(P)`. A lognormal and a Weibull delay have a closed form. A
gamma delay has the Wilson-Hilferty approximation, from which the search
in `epidisttree_sampled_quantile()` converges in about two steps. Any
other family starts the search at a lag of one day.

## Usage

``` r
.edt_delay_logq_cases(data, spec)
```

## Arguments

- data:

  An `epidist_tree_model`.

- spec:

  The model's parameters from
  [`.edt_dpar_spec()`](https://epidisttree.epinowcast.org/reference/dot-edt_dpar_spec.md).

## Value

Stan code as a string.
