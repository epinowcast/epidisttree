# The number of chains to give starting values for

The number of chains to give starting values for

## Usage

``` r
.edt_init_chains(data, args)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- args:

  A named list of the arguments given to
  [`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  in `...`, which are passed on to `fn`.

## Value

The number of chains, or `NULL` when
[`update()`](https://rdrr.io/r/stats/update.html) keeps the number of
the original fit, which it does not pass on.
