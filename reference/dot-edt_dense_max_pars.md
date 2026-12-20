# Most sampled parameters for which a dense metric is the default

The sampler estimates a dense metric from the draws of the last slow
window of warm-up, which is 500 draws in the default warm-up of 1000
iterations. A covariance matrix of `d` parameters needs many more draws
than `d`, so that its estimate is not dominated by noise. We ask for at
least 10 draws for each parameter, which is 50 parameters.

## Usage

``` r
.edt_dense_max_pars
```
