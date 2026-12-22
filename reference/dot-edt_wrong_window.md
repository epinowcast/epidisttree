# Days a wrong date can fall on

A row with a last contact before its observation time records no date
after the last contact, so the wrong date of an event other than the
entry event falls on a day from `tref` up to `tcens`. The entry event
puts the person in the line list, so its wrong date can fall on any day
of the window. A row without a last contact keeps the whole window.

## Usage

``` r
.edt_wrong_window(ewin, tref, tobs, tcens, limited)
```

## Arguments

- ewin:

  Number of days from `tref` a wrong date can fall on. It is `win`
  unless the row is not censored, when wrong dates can fall after the
  last possible root. With a last contact before `tobs`, the wrong date
  of every event but the entry event falls on a day up to `tcens` (see
  `.edt_wrong_window()`).

- tcens:

  Last contact time, on or before `tobs`. It is the last day an event of
  the row can be recorded. Events can happen after it, but they are not
  recorded. An unrecorded event after it may or may not have happened,
  so it carries no evidence beyond having happened, or not yet, by
  `tobs`. This holds for the root and the entry event too. The entry
  event must still have happened by `tobs`. Every recorded date except
  the entry event's is on or before it, so a wrong record of any other
  event comes from an event that happened by `tcens`. The entry event
  puts the row in the line list, so its wrong record needs only to come
  from `tobs`. A correct record, the root window and the normalising
  constant use `tobs`.

- limited:

  Whether the event is one the last contact limits, that is any event
  except the entry event.

## Value

The number of days from `tref`.
