# Choose the families of the delays and of wrong dates

The `family` of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
is shared by every delay. `epidisttree_family()` gives some delays a
different family, by the delay names of
[`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md),
and sets the error family: where a wrong date falls. It returns `family`
as a normal `brms` family that
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
accepts. The families of the named delays are kept in its
`delay_families` element and the error family in `error`.

## Usage

``` r
epidisttree_family(family = brms::lognormal(), ..., error = "uniform")
```

## Arguments

- family:

  The family of the first delay, and of every delay not named in `...`.

- ...:

  Families of other delays, named by delay. The first delay cannot be
  named here, as it takes `family`.

- error:

  The error family, or several for a mixture: any of `"uniform"` (the
  default), `"laplace"` and `"normal"`.

## Value

A `brmsfamily` with `delay_families` and `error` elements.

## Details

The error families are `"uniform"` (the default), over the row's root
window, and the kernels `"laplace"` (scale `errorscale`) and `"normal"`
(standard deviation `errorsd`), centred on the true date. A kernel
extends to where it falls below 1% of its peak at the 90th percentile of
the prior on its scale, 27 (Laplace) or 18 (normal) days under the
default priors, so it is usually mixed with `"uniform"` (see the [model
article](https://epidisttree.epinowcast.org/articles/model.html) for the
formulas).

Several error families form a mixture, as in
[`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html),
such as `error = c("uniform", "laplace")`. Each family but the first has
a mixing weight named after it, such as `errorthetalaplace`, as its
log-odds against the first family. The kernel parameters and mixing
weights take formulas, such as
`brms::bf(mu ~ 1, errorthetalaplace ~ site)`. Each error family can
appear once.

Any family that
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
supports and `primarycensored` implements can be used:
[`brms::lognormal()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
`Gamma(link = "log")`,
[`brms::weibull()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
[`brms::exponential()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
or
[`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
Character names (`"lognormal"`, `"gamma"`, ...) are also accepted. The
default priors are for the links of these families, so a parameter with
another link needs its own `prior`.
[`Gamma()`](https://rdrr.io/r/stats/family.html) without a link has the
inverse link.

## Examples

``` r
delays <- epidisttree_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death")
)
# Gamma delays, except a Weibull delay from hospitalisation to death.
epidisttree_family(Gamma(link = "log"), hospdeath = brms::weibull())
#> 
#> Family: gamma 
#> Link function: log 
#> 

# Wrong dates near the true date or uniform over the window.
epidisttree_family(error = c("uniform", "laplace"))
#> 
#> Family: lognormal 
#> Link function: identity 
#> 

# The distributions of a chronofix delay map, one per delay.
delay_map <- data.frame(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  distribution = c("gamma", "log-normal", "gamma")
)
delays <- as_epidisttree_delays(delay_map)
dist <- sub("log-normal", "lognormal", delay_map$distribution)
do.call(
  epidisttree_family,
  c(list(dist[1]), stats::setNames(as.list(dist[-1]), delays$name[-1]))
)
#> 
#> Family: gamma 
#> Link function: log 
#> 
```
