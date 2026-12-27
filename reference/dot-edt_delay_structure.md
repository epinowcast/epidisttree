# Tree structure of each pathway

Checks every pathway's delays form a tree with one root and returns, per
pathway, the parent event and the delay into each event, the events in
topological order (root first) and the depth of the tree.

## Usage

``` r
.edt_delay_structure(delays)
```

## Arguments

- delays:

  An `epidisttree_delays` object.

## Value

A list with `events`, `pathways` and integer matrices `active`,
`parent`, `pdelay` and `order` (pathways by events), and `depth`.
