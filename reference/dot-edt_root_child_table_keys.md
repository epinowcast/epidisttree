# Which rows share the table of each child of the root

Which rows share the table of each child of the root

## Usage

``` r
.edt_root_child_table_keys(rows, root_children, n_root_children)
```

## Arguments

- rows:

  Output of
  [`.edt_index_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_index_rows.md).

- root_children:

  The children of the root of each pathway, from
  [`.edt_root_children()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_children.md).

- n_root_children:

  Number of children of the root of the pathway with the most.

## Value

A list of two matrices with a row for each row of data and a column for
each child: `keys`, the same for rows that share a table and `NA`
without a child, and `size`, the length of the table.
