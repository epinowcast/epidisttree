# One case per delay of the family's density or distribution function

The delay's own Stan density or distribution function, written in terms
of the model's distributional parameters on row `i`. The distribution
function of a lognormal, gamma or generalised gamma delay is
`primarycensored`'s, whose gradient is finite at a lag so short that its
probability rounds to 0. That of a Weibull delay is
`epidisttree_weibull_logcdf()`, which is finite there with every version
of Stan. The cases return the log density, or the log distribution
function.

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
