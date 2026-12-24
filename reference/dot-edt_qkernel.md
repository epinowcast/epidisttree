# Delay probabilities between the times of two events

For a delay out of an event at a node and into an event at a node, the
probability of each lag in days and child node. A parent that is not at
a node has its time integrated out by the primary event distribution. A
child that is not at a node falls in a day, and a child at a node in a
small interval around each node, so a lag of nearly zero is a difference
of the distribution function rather than a density. The nodes of a day
share out its exact probability. Each parent's row is divided by its sum
over the lags below `D`, which truncates the delay. This is
`epidisttree_node_kernel()` and `epidisttree_share_days()` in Stan.

## Usage

``` r
.edt_qkernel(family, dpars, D, nodes, parent, child, pgrowth = NULL)
```

## Arguments

- family:

  Name of the delay's family.

- dpars:

  List of the delay's parameters, a vector of draws each.

- D:

  Maximum delay.

- nodes:

  Output of
  [`.edt_node_weights()`](https://epidisttree.epinowcast.org/reference/dot-edt_node_weights.md).

- parent, child:

  Whether the parent and child are at nodes.

- pgrowth:

  Growth rates of the primary event, or `NULL`.

## Value

A draw by lag by parent node by child node array.
