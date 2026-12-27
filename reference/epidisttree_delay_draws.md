# Keep the `epidisttree_delay_draws` class through `dplyr` verbs

Base subsetting, renaming and the `dplyr` verbs keep the
`epidisttree_delay_draws` class, and with it the
[plot()](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md)
method.

## Usage

``` r
# S3 method for class 'epidisttree_delay_draws'
x[...]

# S3 method for class 'epidisttree_delay_draws'
names(x) <- value

# S3 method for class 'epidisttree_delay_draws'
dplyr_reconstruct(data, template)

# S3 method for class 'epidisttree_delay_draws'
dplyr_row_slice(data, i, ...)

# S3 method for class 'epidisttree_delay_draws'
dplyr_col_modify(data, cols)

# S3 method for class 'epidisttree_delay_draws'
group_by(.data, ..., .add = FALSE, .drop = TRUE)

# S3 method for class 'epidisttree_delay_draws'
ungroup(x, ...)
```

## Arguments

- x, .data, data:

  An `epidisttree_delay_draws` object.

- template, i, cols, value, ..., .add, .drop:

  Passed to the underlying method.

## Value

The modified object with the `epidisttree_delay_draws` class.

## See also

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md),
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)
