# Probability of entry with no date recorded, given the root's day

The `h` of the root in
[`.edt_none_recorded()`](https://epidisttree.epinowcast.org/reference/dot-edt_none_recorded.md),
for the root falling `0` to `L - 1` days before the observation time.

## Usage

``` r
.edt_none_recorded_root(pars, g, entry, st, D, L)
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

  Group index.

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

  Maximum delay of each delay, from
  [`.edt_limits()`](https://epidisttree.epinowcast.org/reference/dot-edt_limits.md).

- L:

  Number of days to compute. From the pathway's reach plus one day on,
  `h` no longer changes.

## Value

A draw by day matrix.
