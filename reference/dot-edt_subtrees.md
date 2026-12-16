# Events below each event of a pathway

Events below each event of a pathway

## Usage

``` r
.edt_subtrees(st, g, D)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- g:

  Pathway.

- D:

  One maximum delay for every delay, or one per delay.

## Value

A list with `members`, for each event the event and every event below
it, and `reach`, for each event the longest sum of the maximum delays
along a path from its parent's date to an event below it. Both are empty
or `0` for events outside the pathway.
