# Upward pass of the `epidisttree` likelihood for one individual

The likelihood of
[`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md),
given that the individual is in the line list.

## Usage

``` r
.edt_upward(rw)
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

## Value

The output of
[`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md),
with the log-likelihood per draw as `loglik` and the log normalising
constant it was divided by as `lnorm` (see
[`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)).
