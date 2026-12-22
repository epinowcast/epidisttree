# Stop when new data have other settings than the fit

Stop when new data have other settings than the fit

## Usage

``` r
.edt_check_settings(data, family)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

## Value

`NULL`, invisibly, or an error naming the settings.
