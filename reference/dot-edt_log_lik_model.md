# The compiled program of the row log-likelihoods

Compiled once for each version of the code, in the user cache directory,
and in a new R session found there again.

## Usage

``` r
.edt_log_lik_model(code)
```

## Arguments

- code:

  Stan code from
  [`.edt_log_lik_program()`](https://epidisttree.epinowcast.org/reference/dot-edt_log_lik_program.md).

## Value

A `cmdstanr` model, or `NULL` if CmdStan is not available or the code
does not compile.
