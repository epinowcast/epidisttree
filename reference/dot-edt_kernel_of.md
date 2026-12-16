# Delay probabilities for one delay of an upward pass

The daily pmf of `pars` when neither event is at a node, and otherwise
[`.edt_qkernel()`](https://epidisttree.epinowcast.org/reference/dot-edt_qkernel.md)
from `pars$qspec`, a list with the `family` of each delay, its `dpars`,
`pgrowth` and a `cache` environment, which holds each kernel once.

## Usage

``` r
.edt_kernel_of(pars, k, parent, child, D)
```

## Arguments

- pars:

  Parameters as in
  [`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md),
  with `nodes` and `qspec`.

- k:

  The delay.

- parent, child:

  Whether the parent and child are at nodes.

- D:

  Maximum delay of the delay.

## Value

A draw by lag by parent node by child node array.
