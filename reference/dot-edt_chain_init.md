# Starting values for each chain

Starting values for each chain

## Usage

``` r
.edt_chain_init(chains, values)
```

## Arguments

- chains:

  Output of
  [`.edt_init_chains()`](https://epidisttree.epinowcast.org/reference/dot-edt_init_chains.md).

- values:

  A function of the chain and the number of chains that returns the
  chain's starting values as a named list.

## Value

A list with an element for each chain. When `chains` is `NULL`, a
function of the chain, which Stan calls for as many chains as it runs.
It spreads the chains as four are, and starts again after the fourth.
