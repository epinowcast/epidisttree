# Rebuild the model for `update()` of a fit

[`update()`](https://rdrr.io/r/stats/update.html) keeps the `stanvars`
of the original fit, which follow the rows it was fitted to, its formula
and the reach of its error kernel. With new data, a new formula or a
prior on an error kernel, the data are transformed as
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
does, and the `stanvars` built from the result. A fit stores its data
transformed and without attributes, so rows of `fit$data`, which is what
[`brms::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
and
[`brms::reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html)
pass, take the settings of the fit. A new prior is joined to those of
the fit (see
[`.edt_keep_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_keep_priors.md)).

## Usage

``` r
.edt_refit(data, args, family, formula)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- args:

  A named list of the arguments given to
  [`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  in `...`, which are passed on to `fn`.

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

## Value

A list with `data`, the data to fit to, the `formula`, and `args`, with
`newdata`, `stanvars`, `prior`, `formula.` and `family` replaced. When
nothing needs a rebuild, or with `stanvars` from the user, only the
prior and the family are replaced, and only when `args` has a prior or
another algorithm. `algorithm` is that of the fit when `args` has none.
