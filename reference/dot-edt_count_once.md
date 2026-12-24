# A fit with each row counted as one person

The log-likelihood of a row is that of one person times `n`. The methods
of `brms` call each other, so the class of the model is dropped for the
methods in
[epidisttree-loo](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)
to leave the fit to them. The criteria kept with the fit are of people
and not of rows, so they are dropped too.

## Usage

``` r
.edt_count_once(x)
```

## Arguments

- x:

  A fit.

## Value

`x` with an `n` of one for the rows that hold people.
