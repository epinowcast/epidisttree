# Scales of the error kernels at given draws

Scales of the error kernels at given draws

## Usage

``` r
.edt_draw_sizes(pars, n_s, draw)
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

- n_s:

  Number of draws.

- draw:

  Index of the draw of each date.

## Value

A list of the scale parameters of the kernels in `pars`, by name, each
with one value per date.
