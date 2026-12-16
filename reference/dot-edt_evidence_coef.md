# Coefficients of the evidence each event's record gives

The evidence about an event's true date `t` is
`A * 1(t = date) + B * 1(t <= T) + C * 1(t > T)`, with `T` the
observation time.

## Usage

``` r
.edt_evidence_coef(dates, obs, pars, win, tlim, entry)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- obs:

  Whether each event is recorded.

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

- tlim:

  Observation time.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).

## Value

A list of draw by event matrices `A`, `B` and `C`.
