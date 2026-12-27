# Specify the delays between events in a line list

Describes which events follow which. Each row is a delay from the event
`from` to the event `to`. Within a pathway the delays must form a tree
with a single root event (for example onset), so that every other event
has exactly one preceding event.

## Usage

``` r
epidisttree_delays(from, to, pathway = NULL, name = NULL)
```

## Arguments

- from, to:

  Character vectors of event names. They must match columns of the line
  list.

- pathway:

  Optional list (or vector) giving, for each delay, the pathways it
  applies to. `NULL` means a single pathway with every delay.

- name:

  Optional names of the delays, used by
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  and to suffix the distributional parameters of every delay but the
  first. Every name, the first included, is lower case letters only.
  Defaults to the letters of `paste0(from, to)`.

## Value

A data frame of class `epidisttree_delays`.

## Details

Pathways only say which events can happen to an individual. Individuals
who are never hospitalised, for example, have no hospitalisation event
and their outcome follows onset directly. A delay that applies to
several pathways has one set of parameters. Differences between
pathways, or any other covariate, go in the `brms` formula of the
delay's parameters, for example `muhd ~ pathway`. This replaces the
separate per-group delays of `chronofix`.

The delays' distribution families are set when fitting, as in `epidist`.
The `family` of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
is shared by every delay, and
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
gives some delays a different family.

Each delay gets its own distributional parameters, named after the
delay. The first delay uses the plain names (`mu`, `sigma` for a
lognormal), so it is the delay
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
treats as the main one. Later delays append their `name`, so a lognormal
delay named `hd` has `muhd` and `sigmahd`.

## See also

Other delays:
[`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md)

## Examples

``` r
epidisttree_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death")
)
#>    from     to        name pathway
#> 1 onset report onsetreport     all
#> 2 onset   hosp   onsethosp     all
#> 3  hosp  death   hospdeath     all
```
