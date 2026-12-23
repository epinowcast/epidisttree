# True values from the other arguments of the simulator

True values from the other arguments of the simulator

## Usage

``` r
.edt_simple_values(simple, delays, st, kinds)
```

## Arguments

- simple:

  The values of the arguments, as built by
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).

- delays:

  The delays, with families.

- st:

  The delay structure.

- kinds:

  The error families.

## Value

A list with `values`, on their natural scale and named by distributional
parameter, `given`, the parameters the call gives, and `events`, the
per-event offsets the probabilities need.
