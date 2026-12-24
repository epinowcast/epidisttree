# Whether the arguments are those of `update()` and not of a first fit

The data of a fit have no attributes.

## Usage

``` r
.edt_updating(data, args)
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

`TRUE` or `FALSE`.
