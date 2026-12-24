# Say when a prior on every root curve term does not reach them all

`brms` uses the prior of a term over one for the whole class, so the
priors of
[`.edt_growth_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_growth_priors.md)
stay when the user sets `class = "b"` for `lroot` without naming a term.
A special prior for the whole class, such as `horseshoe()`, cannot be
used with them.

## Usage

``` r
.edt_inform_whole_prior(prior)
```

## Arguments

- prior:

  The prior of the fit, or `NULL` when it is not known.

## Value

`NULL`, called for its message, which has the class
`epidisttree_growth_prior`, or an error for a special prior.
