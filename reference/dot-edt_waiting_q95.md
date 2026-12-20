# The 95th percentile of a delay when rows are still waiting for it

Rows still waiting for the later date are cut short by the observation
date, so they count as followed up to it. The percentile is the
Kaplan-Meier one, taken again with the maximum delay it gives, until it
repeats.

## Usage

``` r
.edt_waiting_q95(x, followed, q95, limit_of, min_rows)
```

## Arguments

- x:

  The recorded delays.

- followed:

  The days each waiting row was followed.

- q95:

  The percentile of the recorded delays.

- limit_of:

  Function that gives the maximum delay of a percentile.

- min_rows:

  Fewest recorded delays to allow for censoring.

## Value

A list with the percentile `q95` and whether too `few` rows were
followed long enough, so it is the one of the recorded delays.
