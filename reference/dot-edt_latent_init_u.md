# Starting times within the day of a latent time model

Each event starts later in its day than its parent, by its depth in the
pathway's tree. A recorded date that is not after its parent's gives a
zero density whatever the time, and only a wrong date can explain it.

## Usage

``` r
.edt_latent_init_u(data)
```

## Arguments

- data:

  An `epidist_tree_latent_model` with a pathway for each row.

## Value

A matrix with a row for each individual of `data` and a column for each
event, with values strictly between 0 and 1.
