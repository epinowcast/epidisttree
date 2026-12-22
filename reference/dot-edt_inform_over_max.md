# Say how many recorded delays are over their maximum

Say how many recorded delays are over their maximum

## Usage

``` r
.edt_inform_over_max(data, allowed = 0L)
```

## Arguments

- data:

  The model columns, with the attributes of an `epidist_tree_model`.

- allowed:

  Days a recorded delay can reach past `max_delay - 1` and still be
  possible. It is 1 for the latent model, which cuts the time between
  two events at `max_delay`, so their days can be `max_delay` apart.

## Value

`NULL`, called for its message.
