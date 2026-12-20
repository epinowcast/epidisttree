# Sample true dates and error indicators for one individual

Forward filtering, backward sampling from the beliefs of
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).

## Usage

``` r
.edt_sample(dates, g, pars, st, D, win, up, upper = dates)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it). With `nodes` (see
  [`.edt_node_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_node_pars.md))
  an event whose time within its day is shared by two or more delays and
  that is unrecorded between records is integrated over that time at the
  nodes, and its beliefs are a list with a matrix for each node. Only
  the log-likelihood is meant to use them.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay. Each pmf in
  `pars` covers the largest.

- win:

  Number of days a wrong date can fall on, the `ewin` of
  [`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).

- up:

  Output of
  [`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).

- upper:

  Integer vector of the last day of each recorded date, as `dates`. A
  date known only to a range of days has the range's last day here and
  its first in `dates`. Its true date is a day of the range, or the
  record is wrong. `dates` by default, a single day.

## Value

A list of draw by event matrices: `true` (relative true dates, `NA` for
events outside the group) and `error` (logical, `NA` where no date was
recorded).
