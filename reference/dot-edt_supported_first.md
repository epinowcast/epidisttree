# Each row's first recorded date and whether another date supports it

Another recorded date supports the first when both can be right on one
of the row's possible pathways, with every delay of that pathway shorter
than its maximum. The other events of the pathway are left free, so an
unrecorded event between the two, or one that both follow, is allowed
for.

## Usage

``` r
.edt_supported_first(date_mat, upper_mat, paths, st, max_delay)
```

## Arguments

- date_mat, upper_mat:

  Matrices of the first and last day of each recorded date. The first
  recorded date of a row is the one with the earliest last day, as the
  root can fall up to that day.

- paths:

  The possible pathways of each row, as a bit for each.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- max_delay:

  Maximum delay of each delay.

## Value

A list with `day`, the last day of each row's first recorded date, and
`supported`, whether another date supports it.
