# The growth prior made the same forwards and backwards in time

Independent standard normal priors on the coefficients of `steps` give
the growth of the curve a covariance. The prior here has the average of
that and the same covariance with the days of each curve reversed.
`mgcv` can return the basis of a smooth in either day order, depending
on the computer and its number of threads, and this prior is the same
for both. Curves that the columns cannot make in reverse, such as
`log(root_day)`, are replaced by the closest that they can.

## Usage

``` r
.edt_growth_root(steps, in_bs, curves)
```

## Arguments

- steps:

  The columns of
  [`.edt_growth_changes()`](https://epidisttree.epinowcast.org/reference/dot-edt_growth_changes.md),
  scaled.

- in_bs:

  Whether each column is of a smooth. `brms` keeps the two kinds in
  vectors of their own.

- curves:

  Number of root curves, whose rows alternate in `steps`.

## Value

A lower triangular matrix. Its product with its transpose is the prior
covariance of the coefficients.
