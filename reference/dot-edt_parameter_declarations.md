# The declarations in a block of a Stan program

The declarations in a block of a Stan program

## Usage

``` r
.edt_parameter_declarations(code, block = "parameters")
```

## Arguments

- code:

  The Stan code of a `brms` model.

- block:

  Name of the block.

## Value

A character vector with a declaration in each element, without comments
and bounds. Blocks after the parameters also have statements, without
the lines inside loops. It is empty without the block.
