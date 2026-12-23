# Probability of entry with no date recorded

The upward pass of the likelihood with every date unrecorded, on days
before the observation time rather than on calendar days. Let `h_e(x)`
be the probability that nothing at or below event `e` is recorded, and
that the entry event has happened if it is there, given that `e` falls
`x` days before the observation time. An event that has happened is
unrecorded with probability `pmiss`, so `h_e(x)` is `pmiss` times the
messages from the children of `e` for `x >= 0`. After the observation
time nothing below `e` has happened, so `h_e(x)` is `0` if the entry
event is at or below `e` and `1` otherwise. Past the longest path of
maximum delays less one day every event has happened, and `h` at the
root no longer changes.

## Usage

``` r
.edt_none_recorded(pars, g, entry, st, D, win)
```

## Arguments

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

- g:

  Index of the pathway.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay. Each pmf in
  `pars` covers the largest.

## Value

The probability for each draw, averaged over the root falling `0` to
`win - 1` days before the observation time.
