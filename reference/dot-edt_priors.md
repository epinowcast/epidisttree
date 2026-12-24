# Default priors of the `epidisttree` model

The one place the model's default priors are set, on the link scale of
each parameter. They are listed in
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

## Usage

``` r
.edt_priors()
```

## Value

A named list, of prior strings but for `lroot_growth`: `delay_mu`,
`delay_other`, `perror`, `errorscale`, `errorsd`, `errortheta` (each
mixing weight), `pmiss`, `offset` (each per-event offset of `perror` and
`pmiss`), `ppath` (each pathway probability parameter), `pgrowth`,
`lroot_growth`, the standard deviation of the root curve's growth in a
day (see
[`.edt_growth_sd()`](https://epidisttree.epinowcast.org/reference/dot-edt_growth_sd.md)),
and `lroot_sds`.
