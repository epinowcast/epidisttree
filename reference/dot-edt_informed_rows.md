# The rows with something to say about a parameter

For a parameter of a delay these are the rows of people with a record of
the event it ends in. With a covariate that follows the pathway they are
the rows of the pathways each person can be on. For the root curve they
are the days of the curves of the people.

## Usage

``` r
.edt_informed_rows(x, n, par, known)
```

## Arguments

- x:

  A fit.

- n:

  The count of each row.

- par:

  The parameter, or a parameter of a non-linear formula.

- known:

  Whether to use only people whose pathway is known.

## Value

Row numbers.
