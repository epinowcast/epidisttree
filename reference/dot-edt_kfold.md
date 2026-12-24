# K-fold cross-validation of one fit

K-fold cross-validation of one fit

## Usage

``` r
.edt_kfold(x, fold, used, joint, save_fits, ...)
```

## Arguments

- x:

  A fit.

- fold, used, joint:

  Output of
  [`.edt_folds()`](https://epidisttree.epinowcast.org/reference/dot-edt_folds.md),
  [`.edt_use_folds()`](https://epidisttree.epinowcast.org/reference/dot-edt_use_folds.md)
  and
  [`.edt_joint()`](https://epidisttree.epinowcast.org/reference/dot-edt_joint.md).

- save_fits:

  Whether to keep the refits.

- ...:

  Arguments for the refits and
  [`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html).

## Value

A `kfold` object.
