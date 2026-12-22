# Mixture likelihood of an individual with several possible pathways

The likelihood of one row given that its pathway is one of `set`, with
pathway probabilities `exp(lpp)`. Each possible pathway has its own
parameters, as with a covariate derived from the pathway. The numerator
sums the unnormalised likelihood of each possible pathway, weighted by
its probability. The denominator is the probability of being in the line
list, averaged over every pathway, so the pathway is a categorical
outcome of the model.

## Usage

``` r
.edt_mix_loglik(
  dates,
  set,
  lpp,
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

- set:

  Indices in `st$pathways` of the row's possible pathways.

- lpp:

  Log probability of each pathway, one per pathway in `st$pathways`, or
  a draw by pathway matrix.

- tobs, tref, win:

  Observation time, first day of the root window and number of days in
  it, as in the prepared data. `tobs` is `Inf`, or at least
  `.edt_inf_time`, for no censoring.

- pars:

  A list with one parameter list per pathway, each as in
  [`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).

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

The log-likelihood per draw.
