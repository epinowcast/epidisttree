# The family of each delay

`family` is the family of every delay, except those named in its
`delay_families` element (see
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)).

## Usage

``` r
.edt_delay_families(family, delays)
```

## Arguments

- family:

  A family, or the output of
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).

- delays:

  An `epidisttree_delays` object.

## Value

A list with the resolved family of each delay.
