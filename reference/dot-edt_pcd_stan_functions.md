# The `primarycensored` Stan functions

The `primarycensored` Stan functions the likelihood calls, loaded as
Stan code (`cpp = FALSE`) so either `brms` backend compiles them.
Finding the functions it depends on takes seconds, and the code does not
change within a session, so it is read once and kept.

## Usage

``` r
.edt_pcd_stan_functions()
```

## Value

Stan code as a string.
