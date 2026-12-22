# Check that no event is recorded after the last contact date

Last contact is the last day a person's events can be recorded, so every
recorded date is on or before it. The entry event is checked against it
by
[`.edt_censor_time()`](https://epidisttree.epinowcast.org/reference/dot-edt_censor_time.md),
and without an entry event the root of each pathway is the event that
puts a person in the line list, so it is not checked here. A date known
to a range counts by its first day, which is what `date_mat` holds.

## Usage

``` r
.edt_check_after_contact(cdate, date_mat, st, e)
```

## Arguments

- cdate:

  Last contact dates as days, `NA` for none.

- date_mat:

  Matrix of recorded dates as days, a column for each event.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- e:

  The column of the entry event, `NA` for none.

## Value

`NULL`, or an error that names each event recorded after the last
contact date, the number of rows and an example.
