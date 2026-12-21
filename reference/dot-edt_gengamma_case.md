# Stan code of the density or distribution function of a gengamma delay

Both are in the Stacy form that `primarycensored` takes, with the
`pcd_param` of the family written in terms of the model's parameters on
row `i`. The distribution function is `primarycensored`'s.

## Usage

``` r
.edt_gengamma_case(what, fam, refs)
```

## Arguments

- what:

  `"lpdf"` or `"lcdf"`.

- fam:

  The delay's family.

- refs:

  The Stan references of the delay's parameters on row `i`.

## Value

Stan code as a string.
