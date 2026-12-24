# Apply a function to each fit in a call

Apply a function to each fit in a call

## Usage

``` r
.edt_each_fit(x, dots, one, compare, model_names, calls)
```

## Arguments

- x:

  The first fit.

- dots:

  The `...` of the call, with more fits and other arguments.

- one:

  A function of a fit and the other arguments.

- compare, model_names:

  As in
  [epidisttree-loo](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md).

- calls:

  The code of each argument in the call, for the names.

## Value

The value of `one` for one fit, or a `loolist`.
