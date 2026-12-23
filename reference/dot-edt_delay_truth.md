# True values of one delay

Gives the delay's mean and standard deviation and, for the families
[`.edt_from_moments()`](https://epidisttree.epinowcast.org/reference/dot-edt_from_moments.md)
can invert, its distributional parameters in `brms` names.

## Usage

``` r
.edt_delay_truth(mean, sd, family)
```

## Arguments

- mean, sd:

  Mean and standard deviation of the delay.

- family:

  Family name.

## Value

A named numeric vector.
