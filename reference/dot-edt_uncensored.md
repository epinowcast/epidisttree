# Whether no row of a line list is censored

A row is censored unless its observation time is `Inf`, set by
`obs_date = Inf`. With no row censored `pmiss` only adds a constant to
the log likelihood, so the value it is fixed at does not matter. The
model vignette's missingness section shows why.

## Usage

``` r
.edt_uncensored(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

`TRUE` when every row has `obs_date = Inf` and no last contact date.
