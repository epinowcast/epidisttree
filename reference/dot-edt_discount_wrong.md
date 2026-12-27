# Recorded delays without those likely to come from wrong dates

A wrong date is about as likely to make a delay negative as to make it
long, and a true delay is never negative. So each negative delay is
taken to stand for one long delay from a wrong date, and as many of the
longest delays are dropped. With at least as many negative delays as
others, the recorded delays give little sign of which are wrong, so none
is dropped.

## Usage

``` r
.edt_discount_wrong(x)
```

## Arguments

- x:

  Recorded delays in days, `NA` where a date is missing.

## Value

The non-negative delays, sorted, less as many of the longest as there
are negative ones, or all of them when that would leave none. The
attribute `discounted` gives how many were dropped.
