# Messages from a child event to its parent

For each node `i` of the parent, the sum over the child's nodes `j` and
the lags `d` of `kern[, d + 1, i, j]` times the child's belief `d` days
later, with beliefs after the last day zero. The belief of a leaf takes
few values over the days, as it changes only at its record and the
observation time. Each run of days with one value then adds that value
times the kernel's mass over the run. A belief that changes on many days
is summed over the lags, one lag at a time over every day and draw.

## Usage

``` r
.edt_lag_messages(kern, bel, n_p, D, n_s, n)
```

## Arguments

- kern:

  Array of draws, lags, parent nodes and child nodes.

- bel:

  List of draw by day matrices, one for each child node.

- n_p:

  Number of parent nodes.

- D:

  Number of lags in the kernel.

- n_s:

  Number of draws.

- n:

  Number of days.

## Value

A list of draw by day matrices, one for each parent node.
