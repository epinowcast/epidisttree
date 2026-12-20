# Messages from a child event to its parent

For each node `i` of the parent, the sum over the child's nodes `j` and
the lags `d` of `kern[, d + 1, i, j]` times the child's belief `d` days
later, with beliefs after the last day zero. A belief that is the same
on every day except for a few days, as the evidence of a recorded leaf
is a floor and a spike on its recorded day, needs no sum over the lags.
The floor adds the cumulative kernel to the last lag that falls in the
grid, and each spike adds one lag. The other beliefs are summed over the
lags, one lag at a time over every day and draw.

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
