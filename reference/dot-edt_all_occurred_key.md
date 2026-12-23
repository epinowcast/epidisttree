# Rows whose events have all occurred

A row's reach is the latest an event can fall after its root (see
[`.edt_reach()`](https://epidisttree.epinowcast.org/reference/dot-edt_reach.md)).
A row's events have all occurred when its latest recorded date is at
least its reach before its observation time, or that time is infinite.
The row is pending otherwise. Every event below a root up to the reach
before the observation time has happened by then. A later root makes
every recorded date wrong. So the likelihood of a row whose events have
all occurred is a sum over earlier roots without censoring, plus a term
that depends only on which events are recorded. The Stan likelihood
builds that term once per stratum, pathway and recorded pattern.

## Usage

``` r
.edt_all_occurred_key(dates, g, tobs, st, D, shift = 0L)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.edt_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- tobs:

  Observation time of each row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- shift:

  Largest shift of an error kernel, `0` without one.

## Value

An integer vector, `0` for a pending row and otherwise the index of its
pathway and recorded pattern, from `1` to the number of pathways times
`2^E`.
