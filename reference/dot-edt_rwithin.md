# Draw a root's time within its day

The time is uniform within the day, or follows
[`primarycensored::rexpgrowth()`](https://primarycensored.epinowcast.org/reference/expgrowth.html)
when `pgrowth` is not zero.

## Usage

``` r
.edt_rwithin(n, pgrowth = 0)
```

## Arguments

- n:

  Number of draws.

- pgrowth:

  Exponential growth rate of the root event within its day, one or one
  for each draw.

## Value

Times from 0 to 1.
