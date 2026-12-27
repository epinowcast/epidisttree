# Draw the continuous times of a child event

Each child time is its parent's time plus a continuous delay. The daily
delay between their dates is truncated to `0` to `max_delay - 1` days,
as in the model, by drawing again any that fall outside.

## Usage

``` r
.edt_rchild(parent, family, dpars, max_delay = Inf)
```

## Arguments

- parent:

  Continuous times of the parent, in days.

- family:

  Delay family.

- dpars:

  A named list of the family's parameters, with the names in
  `epidist::epidist_family_dist(family)$dpars`. Each has one value or
  one for each parent.

- max_delay:

  Daily delays are truncated to `0` to `max_delay - 1`.

## Value

The continuous times of the child, in days.
