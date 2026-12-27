# Name of the primary event distribution within a day

The name in `epidist`'s primary event registry (see
[`epidist::epidist_primary()`](https://epidist.epinowcast.org/reference/epidist_primary.html)).
A root curve is uniform within each day.

## Usage

``` r
.edt_primary_name(data)
```

## Arguments

- data:

  An `epidisttree` model data set.

## Value

`"expgrowth"` or `"uniform"`.
