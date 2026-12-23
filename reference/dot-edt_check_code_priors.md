# Stop when `brms` would drop a prior written as Stan code

Stop when `brms` would drop a prior written as Stan code

## Usage

``` r
.edt_check_code_priors(prior)
```

## Arguments

- prior:

  A `brmsprior` for [`update()`](https://rdrr.io/r/stats/update.html).

## Value

`prior`, or an error when it has more than one such prior.
