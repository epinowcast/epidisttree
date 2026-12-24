# Replace a person's values in a `loo` object by those of a refit

Replace a person's values in a `loo` object by those of a refit

## Usage

``` r
.edt_replace_loo(x, at, ll, full, chain)
```

## Arguments

- x:

  A `loo` object.

- at:

  The people to replace, who are identical.

- ll:

  The log-likelihood of one of them in the refit.

- full:

  Their log-likelihood in the fit.

- chain:

  The chain of each draw of `ll`.

## Value

`x`, without new estimates.
