# Strata's ranges, pathways and pmfs as one array

Strata's ranges, pathways and pmfs as one array

## Usage

``` r
.edt_pack_strata(strata)
```

## Arguments

- strata:

  The output of
  [`.edt_strata()`](https://epidisttree.epinowcast.org/reference/dot-edt_strata.md).

## Value

An integer matrix with a row for each stratum and, side by side, columns
1 to 3 for `range`, then one column per pathway for `paths`, then one
column per delay for `pmf`.
