# Which rows share the table of each child of the root

Which rows share the table of each child of the root

## Usage

``` r
.edt_kid_table_keys(rows, kids, n_kids)
```

## Arguments

- rows:

  Output of
  [`.edt_index_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_index_rows.md).

- kids:

  The children of the root of each pathway, from
  [`.edt_kids()`](https://epidisttree.epinowcast.org/reference/dot-edt_kids.md).

- n_kids:

  Number of children of the root of the pathway with the most.

## Value

A list of two matrices with a row for each row of data and a column for
each child: `keys`, the same for rows that share a table and `NA`
without a child, and `size`, the length of the table.
