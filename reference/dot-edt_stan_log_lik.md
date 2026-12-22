# Row log-likelihoods from the Stan likelihood

The log-likelihood of each row of a fit, for every draw, from
`tree_rows()` in the Stan code the model is fitted with (see
[`.edt_stan_lpmf()`](https://epidisttree.epinowcast.org/reference/dot-edt_stan_lpmf.md)),
so `log_lik` and `loo` use the same code as the fit. The Stan code is a
program with a `generated quantities` block that calls `tree_rows()`
once for each draw. The distributional parameters of every draw and row
are its data, together with the data the model is fitted to, so it works
for any formula `brms` allows. The arrays that depend on the rows are
built for the rows of `prep`, so it works for new data (see
[`.edt_prep_arrays()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_arrays.md)).
The program is compiled once for each version of the Stan code and kept
in the user cache directory, see
[`tools::R_user_dir()`](https://rdrr.io/r/tools/userdir.html), so it is
compiled again only when the code, the package version or CmdStan
changes. The draws are run in blocks of
`getOption("epidisttree.log_lik_block", 100)`.

## Usage

``` r
.edt_stan_log_lik(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

A draws by rows matrix, or `NULL` if the program cannot be used.

## Details

It needs `cmdstanr` and CmdStan. Without them, or for a model that is
not supported,
[`.edt_log_lik()`](https://epidisttree.epinowcast.org/reference/epidisttree-predict.md)
uses the R likelihood,
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).
Latent models are not supported.
