# The last day of each recorded date of a line list

A date that is a single day ends on itself. An interval ends on the day
given in the column named by `upper`.

## Usage

``` r
.edt_upper_columns(data, events, upper)
```

## Arguments

- data:

  The line list.

- events:

  Event names, which are columns of `data`.

- upper:

  `NULL`, or the `upper` argument of
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

## Value

A named character vector of the column of last days of each event that
has one. These are the columns `upper` names, and the column
`<event>_upr` of any other event, if `data` has it.
