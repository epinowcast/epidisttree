# Probability of entry with no date recorded, given the root's day

The `h` of the root in
[`.edt_none_recorded()`](https://epidisttree.epinowcast.org/reference/dot-edt_none_recorded.md).
With a last contact before the observation time, an event it limits is
recorded only if it happened by the last contact, `delta` days before
the observation time, so it is unrecorded for sure until the root is
`delta` days before the observation time. The days are any integers, so
an infinite observation time is a large day.

## Usage

``` r
.edt_none_recorded_root(pars, g, entry, st, D, ys, delta = 0L)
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

  Maximum delay of each delay, from
  [`.edt_limits()`](https://epidisttree.epinowcast.org/reference/dot-edt_limits.md).

- ys:

  Days before the observation time the root falls, sorted, at least `0`.

- delta:

  Days from the last contact to the observation time, `0` without an
  earlier last contact.

## Value

A draw by day matrix, one column for each of `ys`.
