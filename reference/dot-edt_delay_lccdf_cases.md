# One case per delay of the log of the family's upper tail

That of a lognormal delay is the distribution function of its inverse,
and that of a gamma or generalised gamma delay is `primarycensored`'s. A
Weibull and an exponential delay have a closed form. The Weibull's is
held above `-exp(700)`, as its gradient is not finite once it overflows.

## Usage

``` r
.edt_delay_lccdf_cases(data, spec)
```

## Arguments

- data:

  An `epidist_tree_model`.

- spec:

  The model's parameters from
  [`.edt_dpar_spec()`](https://epidisttree.epinowcast.org/reference/dot-edt_dpar_spec.md).

## Value

Stan code as a string.
