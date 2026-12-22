# Convert a `chronofix` delay map to `epidisttree` delays

In a `chronofix` delay map the groups in one row share a delay, and
groups in separate rows each have their own. Here a delay that runs
between the same events is one delay for all of its pathways, whichever
rows they came from. Put pathway differences in its formula (for example
`mu ~ 0 + pathway`).

## Usage

``` r
as_epidisttree_delays(delay_map)
```

## Arguments

- delay_map:

  A `chronofix` delay map with columns `from` and `to`, and optionally
  `group` and `distribution`.

## Value

A
[`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
object.

## Details

The delay map's `distribution` column is not used, as the families are
set when fitting. Pass them to
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
with
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md),
as in its examples.

## See also

Other delays:
[`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)

## Examples

``` r
delay_map <- data.frame(
  from = c("onset", "onset", "onset", "hosp"),
  to = c("report", "report", "hosp", "death"),
  group = c("community", "hospital", "hospital", "hospital"),
  distribution = "gamma"
)
as_epidisttree_delays(delay_map)
#>    from     to        name             pathway
#> 1 onset report onsetreport community, hospital
#> 2 onset   hosp   onsethosp            hospital
#> 3  hosp  death   hospdeath            hospital
```
