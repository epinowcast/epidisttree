# Delays on the path from the root to the entry event

Delays on the path from the root to the entry event

## Usage

``` r
.edt_entry_path(g, entry, st)
```

## Arguments

- g:

  Index of the pathway.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

Delay indices, from the entry event up to the root.
