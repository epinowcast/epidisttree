# Build a model to simulate from, without sampling

The parameters do not depend on the dates, so every person has the first
day as their root date and no other date.

## Usage

``` r
.edt_unsampled_fit(
  data,
  delays,
  formula,
  family,
  start,
  end,
  max_delay = 30,
  data2 = NULL
)
```

## Arguments

- data:

  The people, one row each.

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- formula:

  Optional formula of the model, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  to give some delays their own or to set the error family.

- start, end:

  First and last possible dates of the root event.

- max_delay:

  Maximum length of each delay in days, one number or one per delay
  named by delay, as in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
  Delays are truncated to `0` to `max_delay - 1` days. `Inf` leaves a
  delay untruncated, for every delay or for some.

- data2:

  Optional named list of the objects that terms of `formula` look up, as
  in [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html),
  such as the matrix `A` of `(1 | gr(district, cov = A))`. The group
  effects are then drawn with that covariance.

## Value

A list with `object`, the unsampled fit, `rows`, the model's data with a
row for each person, and `variables`, the names of the variables the fit
would have.
