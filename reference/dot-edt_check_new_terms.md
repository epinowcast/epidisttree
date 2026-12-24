# Stop when new data give the root curve terms with no prior

[`update()`](https://rdrr.io/r/stats/update.html) keeps the priors of
the fit, so a term for a level that the fit did not have would have a
flat prior. A new fit gives it ours.

## Usage

``` r
.edt_check_new_terms(data, formula, store, prior)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- store:

  The store of the fit's family, with the names of its terms in
  `growth_terms` and its prior in `prior`.

- prior:

  The prior given to [`update()`](https://rdrr.io/r/stats/update.html)
  joined to that of the fit (see
  [`.edt_keep_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_keep_priors.md)),
  or `NULL` for none.

## Value

`NULL`, invisibly, or an error naming the terms.
