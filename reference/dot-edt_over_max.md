# Count the recorded delays over their maximum

A delay counts when both its dates are recorded and it is part of every
pathway the row may have, as another pathway could otherwise explain the
dates. The delay between two ranges of days is the shortest it can be.

## Usage

``` r
.edt_over_max(data, limit)
```

## Arguments

- data:

  The model columns, with the attributes of an `epidist_tree_model`.

- limit:

  The shortest delay in days that is over, one for each delay.

## Value

A data frame with one row per delay: its `name`, the number `n` over,
the number `recorded` and the `longest`, `NA` with none over.
