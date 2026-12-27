# The delay family of the first delay of an `epidisttree` fit

`epidist` uses it to summarise an `epidisttree` fit, with
[`epidist::delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html)
for example.
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
summarises every delay.

## Usage

``` r
# S3 method for class 'epidisttree_family'
epidist_delay_family(family, ...)
```

## Arguments

- family:

  The family of an `epidisttree` fit.

- ...:

  Not used.

## Value

The value of
[`epidist::epidist_delay_family()`](https://epidist.epinowcast.org/reference/epidist_delay_family.html).

## See also

Other postprocess:
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md),
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)
