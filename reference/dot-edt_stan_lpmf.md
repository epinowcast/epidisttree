# The `epidisttree` lpmf for a given data set

The lpmf is the Stan chunk `inst/stan/tree_lpmf.stan`, read with
[`.edt_stan_chunk()`](https://epidisttree.epinowcast.org/reference/dot-edt_stan_chunk.md)
and its placeholders filled in for the model, as epidist does for its
model chunks. Its body, `tree_lpmf_impl()`, is fixed. Each delay's daily
pmf and CDF are built with `primarycensored` once per stratum of rows
sharing their distributional parameters, along with the pmf and CDF of
each pair of delays in sequence that the closed form needs. So is the
log probability of being in the line list for each pathway,
`epidisttree_cond_lnorm()`, which does not depend on a row's dates or
observation time. Every row's recorded dates are passed to
`epidisttree_closed_ll()` where its pathway allows, and to the grid
likelihood `epidisttree_grid_ll()` otherwise, less that log probability,
and weighted by how many individuals share them. What the closed form
needs from each row's dates is built once in R
([`.edt_data_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_data_index.md)),
so each row only looks it up.

## Usage

``` r
.edt_stan_lpmf(data, profile = getOption("epidisttree.profile", FALSE))
```

## Arguments

- data:

  An `epidist_tree_model`.

- profile:

  Whether to keep the Stan
  [`profile()`](https://rdrr.io/r/stats/profile.html) statements.

## Value

Stan code as a string.

## Details

The placeholders are:

- `edt_delay_pmf_cases`, one case per delay in
  `epidisttree_delay_pmf_k()`, with its `primarycensored` parameters;

- `edt_delay_lpdf_cases`, `edt_delay_lcdf_cases` and
  `edt_delay_lccdf_cases`, one case per delay in
  `epidisttree_delay_lpdf_k()`, `epidisttree_delay_lcdf_k()` and
  `epidisttree_delay_lccdf_k()`, with the family's own density,
  distribution function and upper tail;

- `edt_dpar_cases`, one case per distributional parameter in
  `epidisttree_dpar()`;

- `edt_dpars_decl` and `edt_dpars_pack`, the distributional parameters
  as arguments and as the values passed on. They are passed as `brms`
  passes them rather than packed into one array, which would copy them
  on every call;

- `edt_dates_decl` and `edt_dates_pack`, likewise for the recorded
  dates;

- `edt_lq_decl` and `edt_lq_arg`, the root curve as a function declares
  it and as a call passes it, empty without a curve;

- `edt_lq_pass`, the root curve, or a matrix of one 0 without one;

- `edt_root_prior_id`, the root prior: 0 flat, 1 growth, 2 a curve;

- `edt_perror_dp`, `edt_pmiss_dp` and `edt_pgrowth_dp`, the index of
  `perror`, `pmiss` and `pgrowth` among the distributional parameters, 0
  without growth;

- `edt_lroot_dp`, the index of `lroot`, 0 without a root curve;

- `edt_perror_off` and `edt_pmiss_off`, the index of each event's offset
  to `perror` and `pmiss`, 0 for an offset fixed at 0. Such an offset is
  never read, so the default model costs what a shared one does;

- `edt_mix_id`, 1 when the pathway probabilities are in the model, so
  each row mixes over its possible pathways, and 0 otherwise;

- `edt_ppath_dp`, the index of each `ppath` parameter, an empty array
  with one pathway;

- `edt_error_kind`, `edt_error_size_dp` and `edt_error_theta_dp`: each
  error family (1 uniform, 2 Laplace, 3 normal), and the index of its
  kernel parameter and mixing weight (0 for none).

A parameter the formula fixes is passed by `brms` as one value, so it is
declared `real` and read without a row index.

With `options(epidisttree.profile = TRUE)` each stage keeps its Stan
[`profile()`](https://rdrr.io/r/stats/profile.html) statement, so its
time shows in `cmdstanr`'s `$profiles()`. Otherwise each is a plain
block.
