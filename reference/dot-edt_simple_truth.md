# True values without a formula, for each person

True values without a formula, for each person

## Usage

``` r
.edt_simple_truth(simple, delays, moments, st, kinds, n)
```

## Arguments

- simple:

  The values of the arguments, as built by
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).

- delays:

  An `epidisttree_delays` object with families.

- moments:

  Output of
  [`.edt_check_delay_moments()`](https://epidisttree.epinowcast.org/reference/dot-edt_check_delay_moments.md).

- st:

  The delay structure.

- kinds:

  The error families.

- n:

  Number of people.

## Value

As
[`.edt_formula_truth()`](https://epidisttree.epinowcast.org/reference/dot-edt_formula_truth.md),
with one value where people share it.
