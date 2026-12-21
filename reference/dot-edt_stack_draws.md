# Stack a parameter of each draw's pathway into a draw by event matrix

Stack a parameter of each draw's pathway into a draw by event matrix

## Usage

``` r
.edt_stack_draws(s, name)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.edt_date_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_rows.md).

- name:

  `"pmiss"` or `"perror"`.

## Value

A draw by event matrix.
