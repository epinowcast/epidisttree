# Draw wrong dates from an error family

Each wrong date takes an error family with the mixing weights `theta`. A
uniform wrong date keeps its draw from `wrong`. A kernel moves the true
date by `k` days, for `k` from `1` to `W` within `first` to `last`, as
in
[`.edt_kernel()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel.md).

## Usage

``` r
.edt_draw_wrong(wrong, true, first, last, kinds, theta, sizes, W)
```

## Arguments

- wrong:

  Wrong dates drawn uniformly.

- true:

  True dates.

- first, last:

  First and last day a wrong date can take.

- kinds:

  The error families, as in
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).

- theta:

  A date by family matrix of mixing weights.

- sizes:

  A list of the scale parameters of the kernels in `kinds`, by name,
  each with one value per date.

- W:

  Largest shift of a kernel.

## Value

Wrong dates, one per true date.
