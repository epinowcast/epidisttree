# Each component's keys and each individual's components as one array

Each component's keys and each individual's components as one array

## Usage

``` r
.edt_pack_crow(comp, ix)
```

## Arguments

- comp:

  The output of
  [`.edt_components()`](https://epidisttree.epinowcast.org/reference/dot-edt_components.md).

- ix:

  The output of
  [`.edt_data_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_data_index.md).

## Value

An integer matrix with a row for each component and seven columns. The
columns are the pathway (1), whether it is possible (2), its closed form
index or 0 (3), the keys of its far and late messages (4 and 5), the
component of each individual in turn (6, the `unit` array) and whether
its closed form is scoped (7).
