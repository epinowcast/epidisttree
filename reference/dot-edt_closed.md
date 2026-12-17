# Closed-form likelihood for one individual

The same likelihood as
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md),
summed in closed form rather than on a daily grid. Each event's evidence
is a mixture of a point mass at its recorded date and indicators of
falling before or after the observation time (see
[`.edt_evidence_coef()`](https://epidisttree.epinowcast.org/reference/dot-edt_evidence_coef.md)).
Expanding that mixture pins each true date or leaves it free, and the
sum over free dates below the root is a delay pmf, CDF or the pmf or CDF
of two delays in sequence. Only the sum over the root's date remains. It
runs over the days on which the messages vary, and over runs of constant
messages in closed form. Applies to the pathways
[`.edt_closed_ok()`](https://epidisttree.epinowcast.org/reference/dot-edt_closed_ok.md)
accepts.

## Usage

``` r
.edt_closed(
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
  tcens = tobs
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
  last possible root.

- tcens:

  Censoring time of the unrecorded events, on or before `tobs`. An
  unrecorded event after it may or may not have been recorded if it
  happened, so it carries no evidence beyond having happened, or not
  yet, by `tobs`. This holds for the root and the entry event too. The
  entry event must still have happened by `tobs`. Recorded dates, the
  root window and the normalising constant use `tobs`.

## Value

The log-likelihood for each draw. An impossible row gives `-Inf`, as in
Stan.

## Details

The model uses the Stan version, `epidisttree_closed_ll()`. This R
version is the reference the tests check it and the brute-force sums
against.
