# Log weights of an error kernel

Log weights of an error kernel

## Usage

``` r
.edt_kernel_lw(pars, kind, n_s)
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

- kind:

  `"laplace"` or `"normal"`.

- n_s:

  Number of draws.

## Value

A function of the shifts `k` giving a draw by shift matrix of log
weights, from
[`.edt_error_kernels()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_kernels.md).
