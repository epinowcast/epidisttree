# Sum of per-delay values from the root to each event of each pathway

Sum of per-delay values from the root to each event of each pathway

## Usage

``` r
.edt_event_limit(st, x)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- x:

  One value for every delay, or one per delay.

## Value

A numeric matrix with a row per pathway and a column per event. An event
the pathway lacks is `NA`.
