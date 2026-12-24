# Median and spread of the starts from priors

Median and spread of the starts from priors

## Usage

``` r
.edt_start_range(rows, dpar, family)
```

## Arguments

- rows:

  The `prior`, `lb` and `ub` of each value.

- dpar:

  The parameter they belong to, `""` for the `mu` of the first delay.
  `NULL` for a non-linear parameter.

- family:

  The model's family.

## Value

A list with the `median` and the `spread` of each. The spread is half a
standard deviation for a normal prior, and at most `0.5`. It is empty
unless every prior is a normal or Student t that R can evaluate, with
every start within bounds (see
[`.edt_start_bounds()`](https://epidisttree.epinowcast.org/reference/dot-edt_start_bounds.md)).
