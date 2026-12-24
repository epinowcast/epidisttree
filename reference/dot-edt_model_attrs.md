# Set the attributes of the model data

Set the attributes of the model data

## Usage

``` r
.edt_model_attrs(
  out,
  delays,
  st,
  win,
  max_delay,
  entry,
  primary,
  quad_nodes,
  paths,
  root_curve
)
```

## Arguments

- out:

  The model columns.

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- st:

  The tree structure.

- win:

  The root window from
  [`.edt_root_window()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_window.md).

- max_delay:

  Maximum length of each delay in days. A delay is truncated to `0` to
  `max_delay - 1` days. One number for every delay, or a vector named by
  the delay names of `delays` with one for each. `NULL` (the default)
  sets each from its recorded delays, allowing for delays the
  observation date cuts short (see Details). Give it to set each maximum
  yourself. It also sets when a row is treated as not censored (see
  Details). A message counts the recorded delays of `max_delay` days or
  more. The model takes at least one of the two dates of each to be
  wrong. Raise `max_delay` if a delay can truly be that long, and leave
  it if such a delay must be a wrong date.

- entry:

  Optional name of the event that puts an individual in the line list.
  It must be in every pathway. `NULL` (the default), or the name of the
  root event, conditions each individual on at least one recorded date
  on or before the observation time. This suits a line list that adds
  events as they are reported. Name a later event, such as `"hosp"`, for
  a line list defined by that event.

- primary:

  The distribution of each primary event within its day, and the prior
  on the date of the root event. `"curve"` (the default) is uniform
  within the day, with a smooth root curve over calendar time as the
  prior on the root's date. `"uniform"` is uniform within the day with a
  flat prior on the root's date, the prior of `chronofix`. `"expgrowth"`
  adds the growth rate `pgrowth` as a distributional parameter for both.
  See Details.

- quad_nodes:

  Number of Gauss-Legendre nodes for the time within its day of an event
  whose time is shared by two or more delays. The nodes matter for an
  unrecorded event with recorded dates on at least two sides of it. Its
  delays are then integrated over its time rather than over each delay's
  own. The default `1` keeps the daily delay pmfs for every event. Set
  `5` to remove the downward bias in the delay sds that independent
  daily delays give when such events are common. It is slower. Each
  gradient takes 2 to 5 times as long at 5 nodes as at 1 on simulated
  line lists of 2000 people, and about 5 times as long on the Ebola line
  list. Giving every person in the Ebola line list a last contact date
  makes a gradient at 5 nodes take about 12 times as long again. The
  draws of dates use the same nodes as the fit. The counts from
  `posterior_predict()` and `posterior_epred()` use daily delays, and
  differ very little.

- paths:

  Bit mask of each row's possible pathways.

- root_curve:

  Optional fixed root curve, a data frame with columns `date` and
  `incidence` covering every day of the root window, for example from
  `epinowcast` or `EpiNow2`. It replaces the smooth curve of
  `primary = "curve"`, so `primary` must be `"curve"`. See Details.

## Value

`out` with the attributes of an `epidist_tree_model`.
