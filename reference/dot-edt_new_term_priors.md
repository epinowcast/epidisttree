# Join the model's priors for the terms a new formula adds

Join the model's priors for the terms a new formula adds

## Usage

``` r
.edt_new_term_priors(prior, data, formula, data2 = NULL)
```

## Arguments

- prior:

  The `brmsprior` of the fit, or `NULL` when it is not known.

- data:

  The transformed data.

- formula:

  The new formula.

- data2:

  The `data2` of the refit, or `NULL`.

## Value

`prior`, with the model's default priors for other parameters. It is
returned as it is for a fit that does not use the model's defaults.
