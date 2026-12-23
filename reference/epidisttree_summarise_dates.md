# Summarise draws of the true dates

Gives one row per person and event from the draws of
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).
Filter the draws first to summarise some people. Keep every event of a
person whose pathway is unknown, as `p_happened` is a share of the draws
given.

## Usage

``` r
epidisttree_summarise_dates(
  draws,
  obs_date = NULL,
  probs = c(0.025, 0.975),
  thresholds = c(0.05, 0.5, 0.95)
)
```

## Arguments

- draws:

  Output of
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).

- obs_date:

  The date the line list was extracted, or the name of a column of
  `draws` with a date for each person. `NULL`, the default, and `Inf`
  set no date, so an event in the future counts as happened.

- probs:

  Probabilities of the quantiles to return.

- thresholds:

  Three increasing values of `p_error`, at or above which a recorded
  date is labelled a possible, a likely and a highly likely error in
  `status`. The defaults are a 5%, a 50% and a 95% chance that the date
  is wrong, as in `chronofix`. They only set the label, and change
  neither the fit nor the draws.

## Value

A `tibble` with one row per person and event, with columns

- any other columns of `draws` that have one value for each person and
  event, such as covariates, less any named as a column below;

- `.row`, `id`, `pathway`, `event` and `recorded`, as in the draws.
  `pathway` is `NA` for a person whose pathway differs between draws;

- `p_error`, the probability that the recorded date is wrong, `NA` for
  an unrecorded event;

- `p_happened`, the probability that the event has happened by
  `obs_date`, or that it happens at all when there is no `obs_date`;

- `median` and `mean`, of the true date. The mean is a `Date` that can
  hold a fraction of a day, which
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) shows and
  printing does not;

- a column for each of `probs`, named as `posterior` names them, such as
  `q2.5`. The median and quantiles are always dates in the draws;

- `status`, a label that depends only on `p_error` and `p_happened`. For
  a recorded date it is `"Correct"`, when `p_error` is below every
  threshold, `"Possible error"`, `"Likely error"` or
  `"Highly likely error"`. For an unrecorded event it is
  `"Not yet happened"` when `p_happened` is below 0.5, and
  `"Imputed missing"` otherwise.

## Details

The true date of a recorded event is summarised over every draw. That of
an unrecorded event is summarised over the draws in which it has
happened by `obs_date`, so read it as the date given that it has
happened. An event that has happened in no draw has missing dates.

## See also

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md)

## Examples

``` r
draws <- data.frame(
  .row = 1, .draw = 1:4, id = "a", pathway = "all", event = "onset",
  recorded = as.Date("2025-01-20"),
  date = as.Date("2025-01-01") + c(1, 2, 2, 19),
  error = c(TRUE, TRUE, TRUE, FALSE)
)
epidisttree_summarise_dates(draws)
#> # A tibble: 1 × 12
#>    .row id    pathway event recorded   p_error p_happened median     mean      
#>   <dbl> <chr> <chr>   <chr> <date>       <dbl>      <dbl> <date>     <date>    
#> 1     1 a     all     onset 2025-01-20    0.75          1 2025-01-03 2025-01-07
#> # ℹ 3 more variables: q2.5 <date>, q97.5 <date>, status <chr>
# Call a date a likely error only from an 80% chance that it is wrong.
epidisttree_summarise_dates(draws, thresholds = c(0.05, 0.8, 0.95))
#> # A tibble: 1 × 12
#>    .row id    pathway event recorded   p_error p_happened median     mean      
#>   <dbl> <chr> <chr>   <chr> <date>       <dbl>      <dbl> <date>     <date>    
#> 1     1 a     all     onset 2025-01-20    0.75          1 2025-01-03 2025-01-07
#> # ℹ 3 more variables: q2.5 <date>, q97.5 <date>, status <chr>
```
