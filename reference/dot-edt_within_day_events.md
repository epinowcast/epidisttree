# Events of a pathway integrated over their time within the day

Events of a pathway integrated over their time within the day

## Usage

``` r
.edt_within_day_events(g, st, obs, sides = 2L)
```

## Arguments

- g:

  Pathway index.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- obs:

  Logical vector of the recorded events.

- sides:

  On how many sides an event needs recorded dates. The likelihood needs
  two, as with fewer the daily delays give the same probability. Draws
  of the dates need none, as the time is also shared with events that
  are not recorded.

## Value

A logical vector, with one value per event.
