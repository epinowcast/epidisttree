# Recorded dates of the events of each row's pathway

Recorded dates of the events of each row's pathway

## Usage

``` r
.edt_pathway_dates(dates, g, st)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.edt_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

`dates`, with `NA` where the date is unrecorded or the event is not in
the row's pathway.
