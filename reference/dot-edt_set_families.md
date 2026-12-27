# Give each delay its family

Give each delay its family

## Usage

``` r
.edt_set_families(delays, families)
```

## Arguments

- delays:

  An `epidisttree_delays` object.

- families:

  A list with the resolved family of each delay, from
  [`.edt_delay_families()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_families.md).

## Value

`delays` with the family name in `dist` and the family in `family`.
