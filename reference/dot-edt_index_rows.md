# What the closed-form indices are built from

What the closed-form indices are built from

## Usage

``` r
.edt_index_rows(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

A list. These have one entry or row for each row of data:

- `dates` and `upper`: the first and last day of each recorded date,
  from
  [`.edt_pathway_dates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_dates.md).
  They differ for a date known only to a range of days;

- `first` and `last`: the earliest and latest recorded day;

- `g`, `tobs`, `tref`, `ewin` and `stratum`: the row's pathway,
  observation time, first day of the root window, days from it a wrong
  date can fall on, and stratum;

- `all_occurred_key`: the output of
  [`.edt_all_occurred_key()`](https://epidisttree.epinowcast.org/reference/dot-edt_all_occurred_key.md);

- `within_day`: the output of
  [`.edt_row_within_day()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_within_day.md);

- `all_wrong_key`: the pathway and recorded pattern of each row whose
  all-wrong roots are looked up, and `0` for every other row (see
  [`.edt_data_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_data_index.md)).

The others describe the model: the tree structure `st`, the maximum
delays `D`, the number of delays `n_k`, `pairs`, from
[`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md),
`curve`, whether the root prior is a curve, `max_shift`, the largest
shift of an error kernel (see
[`.edt_error_reach_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_reach_of.md)),
and `nodes`, the number of nodes of the time within the day.
