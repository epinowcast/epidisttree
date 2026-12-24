# Give new data that hold only covariates the columns of the model

The parameters depend on the covariates and not on the records of a row,
so any row of the fit can give the other columns, as in
[`.edt_default_newdata()`](https://epidisttree.epinowcast.org/reference/dot-edt_default_newdata.md).
Data with some of these columns, or prepared as an `epidist_tree_model`,
are left as they are.

## Usage

``` r
.edt_fill_newdata(object, newdata)
```

## Arguments

- object:

  A `brmsfit`.

- newdata:

  Data to predict for.

## Value

`newdata` with the model's columns.
