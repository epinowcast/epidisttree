# Log of the row sums of exponentials

The largest of each row is factored out, so a sum cannot overflow.

## Usage

``` r
.edt_row_log_sum_exp(x)
```

## Arguments

- x:

  A matrix of logs.

## Value

`log(rowSums(exp(x)))`.
