# Give a `loo` object of people a value for each row

Give a `loo` object of people a value for each row

## Usage

``` r
.edt_loo_rows(x, people, check = TRUE)
```

## Arguments

- x:

  A `loo` object with a value for each person.

- people:

  Output of
  [`.edt_fit_people()`](https://epidisttree.epinowcast.org/reference/dot-edt_fit_people.md).

- check:

  Whether to stop when `x` is not of these people.

## Value

`x` with a value for each row.
