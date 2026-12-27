# Stop when a default prior is on another link than it was made for

The default priors of the delays are on the link scale of each
parameter, for the links a family has when it is given by name. A
parameter with a prior from the user can have any link.

## Usage

``` r
.edt_check_prior_links(delays, prior)
```

## Arguments

- delays:

  The delays with their families, from
  [`.edt_set_families()`](https://epidisttree.epinowcast.org/reference/dot-edt_set_families.md).

- prior:

  The `brmsprior` of the fit, whose default priors have the `source`
  `"model"`, or `NULL` when it is not known.

## Value

`NULL`, invisibly, or an error naming the parameters.
