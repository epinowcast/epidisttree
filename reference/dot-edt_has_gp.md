# Whether a parameter has a Gaussian process

Whether a parameter has a Gaussian process

## Usage

``` r
.edt_has_gp(prep, x)
```

## Arguments

- prep:

  A `brmsprep` object.

- x:

  An element of `prep$dpars` or `prep$nlpars`.

## Value

`TRUE` or `FALSE`. A non-linear parameter has one when a parameter it
uses does.
