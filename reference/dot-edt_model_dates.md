# The recorded dates of a model as a matrix

The `edt_d` columns of an `epidist_tree_model`, relative to each row's
anchor. A subset of the columns is not a valid model, and `epidist`'s
methods for `epidist_data` warn and drop the class, so the columns are
taken from a plain data frame.

## Usage

``` r
.edt_model_dates(data, prefix = "edt_d")
```

## Arguments

- data:

  An `epidist_tree_model`.

- prefix:

  `"edt_d"` for the first day of each date, `"edt_u"` for the last.

## Value

An integer matrix with one row per row of `data` and one column per
event, `.edt_missing_date` where unrecorded.
