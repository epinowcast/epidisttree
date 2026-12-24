# The Stan code `brms` writes for the root curve's predictor

`brms` computes the `lroot` predictor for every row in its model block,
where the likelihood cannot read it under `reduce_sum`. The statements
that build it are taken from that block and run again on the rows that
hold the days of the window, `edt_rows`. They are the predictor's
declaration and its terms, the terms added row by row, and the Gaussian
process predictions they use. A non-linear curve also takes these for
each of its parameters, then the statements that combine them. Each data
object with a row per row of the data is indexed by `edt_rows`, so the
statements are evaluated for every day of the root window and not for
every row of the data. `brms` code that is not recognised stops with an
error.

## Usage

``` r
.edt_lroot_code(code, forms = "lroot")
```

## Arguments

- code:

  The model's Stan code, from
  [`brms::make_stancode()`](https://paulbuerkner.com/brms/reference/stancode.html)
  without threading.

- forms:

  Output of
  [`.edt_curve_forms()`](https://epidisttree.epinowcast.org/reference/dot-edt_curve_forms.md).

## Value

Lines of Stan code that set `edt_lroot`, the predictor on the rows
`edt_rows`, of which there are `edt_NW`.

## Details

`brms` adds the Gaussian process of a group to the rows of the data in
that group. Those statements are run on every row, and the days of the
window are then read from the result.
