# Replicate the recorded dates of one individual

Draws the true root date from its posterior, simulates the later true
dates forward from the delays and records each event that has happened
by the observation time with probability `1 - pmiss`, or as in
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
when `pmiss` is fixed without censoring. A recorded date is wrong with
probability `perror`, in which case it comes from the error family over
the `ewin` days from `tref`, or the days of them up to the last contact
date. Draws with no recorded date, or whose entry event is after the
observation time, are redrawn, up to 100 times, so that every replicate
is in the line list. Draws still outside it are kept.

## Usage

``` r
.edt_replicate(rw, up = .edt_messages(rw), copies = 1L)
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

- up:

  Output of
  [`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md).

- copies:

  Number of individuals with these recorded dates. Each is replicated
  independently for every draw.

## Value

A matrix of replicated recorded dates relative to the anchor, `NA` where
unrecorded, with one row per copy and draw (draws vary fastest) and one
column per event. Its `error` attribute is a logical matrix of the same
shape, `TRUE` where the replicated date is wrong.
