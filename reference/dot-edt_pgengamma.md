# Distribution function of a generalised gamma delay

In the Stacy form of
[`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html),
whose upper tail is one minus the distribution function and so rounds to
0 at a long delay.

## Usage

``` r
.edt_pgengamma(q, shape, scale = 1, k, lower.tail = TRUE, log.p = FALSE)
```

## Arguments

- q:

  Delays, 0 or more.

- shape, scale, k:

  Parameters of the Stacy form.

- lower.tail, log.p:

  As in [`stats::pgamma()`](https://rdrr.io/r/stats/GammaDist.html).

## Value

A numeric vector.
