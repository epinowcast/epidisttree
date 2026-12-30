# Parameters of each simulated person from a model formula

Builds the model without sampling, gives it one draw made of the true
values and reads every parameter of each person from it, as the
predictions of a fit do.

## Usage

``` r
.edt_formula_truth(
  data,
  delays,
  formula,
  values,
  family,
  error,
  simple,
  start,
  end,
  max_delay,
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

- values:

  Named vector of the true values of the parameters in `formula`. Leave
  it out to get an error that lists the names to copy.

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  to give some delays their own or to set the error family.

- error:

  The error family, or several for a mixture, as in
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).
  `NULL`, the default, uses the error family of `family`, which is
  uniform unless
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  sets another. It stops if both are given and differ.

- simple:

  The values of the other arguments, as built by
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).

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

A list with `dpars`, `pmiss`, `perror`, `sizes`, `theta`, `lpp` and
`lroot`, each with a row or value for each person, and `true`, the data
frames of true values.
