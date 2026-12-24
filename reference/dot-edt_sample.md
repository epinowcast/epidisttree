# Sample true dates and error indicators for one individual

Forward filtering, backward sampling from the beliefs of
[`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md).

## Usage

``` r
.edt_sample(rw, up)
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

- up:

  Output of
  [`.edt_messages()`](https://epidisttree.epinowcast.org/reference/dot-edt_messages.md).

## Value

A list of draw by event matrices: `true` (relative true dates, `NA` for
events outside the pathway) and `error` (logical, `NA` where no date was
recorded).
