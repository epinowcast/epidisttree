# Expected number of recorded dates of one row under its pathway

`sum_e (1 - pmiss_e) J_e(x) / I(x)`, each part averaged over the root's
posterior, where the root falls `x` days before the observation time.
`J_e` is the probability that event `e` and the entry event have both
happened, and `I` the probability that the entry event has happened and
some date is recorded, from
[`.edt_none_recorded_root()`](https://epidisttree.epinowcast.org/reference/dot-edt_none_recorded_root.md).
Without an entry event `J_e` is the cdf of the delays from the root to
`e` and `I` is `1 - h(x)`. With `pmiss` fixed and no censoring the
likelihood takes the recorded events as given, so the count is theirs.

## Usage

``` r
.edt_epred_row(rw, up = .edt_messages(rw))
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

- up:

  Output of
  [`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md).

## Value

A vector with one value per draw.
