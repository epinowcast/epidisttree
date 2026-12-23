# Say which covariate effects on the offsets have a flat prior

`brms` gives a covariate effect a flat prior unless the user sets one.
The effects of `pmiss`, `perror` and the pathway probabilities can then
have an improper posterior, so a fit names them in one message.
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
passes the prior the fit will use to
[`epidist::epidist_stancode()`](https://epidist.epinowcast.org/reference/epidist_stancode.html),
whose methods call this.

## Usage

``` r
.edt_inform_flat_prior(data, formula, args)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- args:

  The `...` of the method. Nothing is said when it has no `prior`, as
  the prior of the fit is then not known.

## Value

`NULL`, called for its message, which has the class
`epidisttree_flat_prior`.
