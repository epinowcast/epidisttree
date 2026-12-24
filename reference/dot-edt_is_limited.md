# Whether the last contact date limits when an event can be recorded

It does not limit the entry event, or the root when there is none.

## Usage

``` r
.edt_is_limited(e, entry, root)
```

## Arguments

- e:

  Indices of events.

- entry:

  Index of the entry event, or `0` for none.

- root:

  Index of the root.

## Value

A logical vector.
