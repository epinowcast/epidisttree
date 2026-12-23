# Check the people to simulate

Check the people to simulate

## Usage

``` r
.edt_check_people(data, n, st)
```

## Arguments

- data:

  `NULL`, or a data frame with one row per person.

- n:

  Number of people.

- st:

  The delay structure.

## Value

A list with `data`, `g`, the index of each person's pathway when `data`
gives it, `id`, when `data` has one, and `covariates`, the names of its
other columns.
