# True values for the covariates of the draws

True values for the covariates of the draws

## Usage

``` r
.edt_covariate_truth(true_values, draws, estimated)
```

## Arguments

- true_values:

  `NULL` or a data frame of true values.

- draws:

  Draws to match.

- estimated:

  Names of columns that hold estimates.

## Value

The rows of `true_values` whose shared covariate columns match a row of
`draws`.
