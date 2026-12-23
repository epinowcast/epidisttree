# Draw the continuous times of a child event

Each child time is its parent's time plus a continuous delay. The daily
delay between their dates is truncated to `0` to `max_delay - 1` days,
as in the model, by drawing again any that fall outside.

## Usage

``` r
.edt_rchild(parent, family, mean = NA, sd = NA, max_delay = Inf, dpars = NULL)
```

## Arguments

- parent:

  Continuous times of the parent, in days.

- family:

  Delay family.

- mean, sd:

  Mean and standard deviation, used when `dpars` is `NULL`.

- max_delay:

  Daily delays are truncated to `0` to `max_delay - 1`.

- dpars:

  `NULL`, or a named list of the family's parameters in the names of
  [`epidist::epidist_family_dist()`](https://epidist.epinowcast.org/reference/epidist_family_dist.html),
  which replaces `mean` and `sd`. Each has one value or one for each
  parent.

## Value

The continuous times of the child, in days.
