# Default maximum delay of each delay from the recorded delays

As described in
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

## Usage

``` r
.edt_default_max_delay(
  date_mat,
  g,
  st,
  obs_time_threshold,
  names,
  row_obs = NULL,
  paths = NULL,
  min_rows = 20L
)
```

## Arguments

- date_mat:

  Matrix of recorded dates as integers, one column per event.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- obs_time_threshold:

  Ratio of the maximum delay to the 95th percentile of the recorded
  values of each delay.

- names:

  The delay names.

- row_obs:

  Time each row was followed, its observation time or its last contact
  date if that is earlier, `Inf` where rows are not censored. `NULL`
  takes every row as not censored.

- paths:

  Bit mask of each row's possible pathways. `NULL` takes the pathway `g`
  only.

- min_rows:

  Fewest recorded delays to allow for censoring.

## Value

A named integer vector with one maximum delay per delay.
