# Probability that an event and the entry event have both happened

Both events' times are the root's plus the sum of the delays on their
path. They share the path to their lowest common ancestor `a`, and then
each has its own delays from `a`. With the root `x` days before the
observation time the probability is `sum_t pa(t) Fe(x - t) Fn(x - t)`,
where `pa` is the pmf of the delays from the root to `a` and `Fe` and
`Fn` are the cdfs of the delays from `a` to the event and to the entry
event. It is the cdf of the event's own path when the entry event is the
root or above the event, and of the entry event's when the event is the
root or above it. Without an entry event (`entry` is `0`) it is the
event's cdf.

## Usage

``` r
.edt_joint_happened(pars, g, e, entry, st, L, delta = 0L)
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

- e:

  The event.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- L:

  Number of days to compute, from `0` to `L - 1`. From the pathway's
  reach plus one day on every event has happened.

- delta:

  Days the entry event's horizon is after the event's, for an event that
  must have happened by a last contact before `tobs`. The entry event's
  cdf is read `delta` days later, and the day is the event's.

## Value

A draw by day matrix with the probability for each day the root falls
before the observation time.
