# Nodes of the time within the day and their weights

The weights of the nodes of a root follow the primary event
distribution, so they are flat without growth and rise with
`exp(rate * u)` with it. A child's weights are the plain Gauss-Legendre
weights.

## Usage

``` r
.edt_node_weights(n, pgrowth = NULL)
```

## Arguments

- n:

  Number of nodes.

- pgrowth:

  Growth rates, one per draw, or `NULL`.

## Value

A list with the nodes `u`, their plain weights `glw` and `w`, a draw by
node matrix of the weights of a root.
