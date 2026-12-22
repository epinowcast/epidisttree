# Upward pass of the `epidisttree` likelihood for one individual

An R version of the Stan likelihood on a daily grid that spans the whole
root window, vectorised over draws. Every node, leaves included, is
convolved on the grid, which makes it an independent check of the closed
forms used in Stan. The beliefs it returns are used to sample the true
dates.

## Usage

``` r
.edt_upward(
  dates,
  g,
  tobs,
  tref,
  win,
  pars,
  st,
  D,
  entry = 0L,
  ewin = win,
  tcens = tobs,
  upper = dates
)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- tobs, tref, win:

  Observation time, first day of the root window and number of days in
  it, as in the prepared data. `tobs` is `Inf`, or at least
  `.edt_inf_time`, for no censoring.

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

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).

- ewin:

  Number of days from `tref` a wrong date can fall on. It is `win`
  unless the row is not censored, when wrong dates can fall after the
  last possible root. With a last contact before `tobs`, the wrong date
  of every event but the entry event falls on a day up to `tcens` (see
  [`.edt_wrong_window()`](https://epidisttree.epinowcast.org/reference/dot-edt_wrong_window.md)).

- tcens:

  Last contact time, on or before `tobs`. It is the last day an event of
  the row can be recorded. Events can happen after it, but they are not
  recorded. An unrecorded event after it may or may not have happened,
  so it carries no evidence beyond having happened, or not yet, by
  `tobs`. This holds for the root and the entry event too. The entry
  event must still have happened by `tobs`. Every recorded date except
  the entry event's is on or before it, so a wrong record of any other
  event comes from an event that happened by `tcens`. The entry event
  puts the row in the line list, so its wrong record needs only to come
  from `tobs`. A correct record, the root window and the normalising
  constant use `tobs`.

- upper:

  Integer vector of the last day of each recorded date, as `dates`. A
  date known only to a range of days has the range's last day here and
  its first in `dates`. Its true date is a day of the range, or the
  record is wrong. `dates` by default, a single day.

## Value

A list with the log-likelihood per draw, the log normalising constant it
was divided by (see
[`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)),
the grid, the beliefs and `p_error`. That holds, for each recorded
event, a draw by day matrix over the days of its record, with the
probability that the record is wrong when the true date is that day.
