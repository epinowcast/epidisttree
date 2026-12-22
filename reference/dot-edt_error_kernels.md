# The error kernels

The one list of what sets each kernel apart.

## Usage

``` r
.edt_error_kernels()
```

## Value

A list named by kernel. Each has its `size`, the name of its scale
parameter, its `reach`, the shift in units of that scale where its
weight falls to 1% of its peak, and `log_weight`, a function of the
scales `s` and shifts `k` that gives a scale by shift matrix.
