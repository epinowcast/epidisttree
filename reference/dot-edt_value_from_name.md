# Values of a pathway covariate for pathways with no known row

A pathway with no known row has no recorded value of a covariate, as
community survivors have no outcome report to close them. Where each
pathway that has values has one, and each is the same word of its name,
the name settles the rest. So `outcome` is the last word of
`hospitalised-alive`, and of `community-alive` too. At least two
pathways must have values, and one word position must hold for all of
them.

## Usage

``` r
.edt_value_from_name(each, pathways)
```

## Arguments

- each:

  A list with the recorded values of each pathway.

- pathways:

  The pathway names.

## Value

`each`, with the pathways that had no value given one where the name
settles it.
