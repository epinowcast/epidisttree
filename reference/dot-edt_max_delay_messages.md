# The messages and warnings of the default maximum delays

The messages and warnings of the default maximum delays

## Usage

``` r
.edt_max_delay_messages(max_delay, discounted, filled, few, n_values, min_rows)
```

## Arguments

- max_delay:

  The named maximum delays.

- discounted:

  Number of the longest recorded delays left out.

- filled:

  Delays with no recorded pair, which take the largest.

- few:

  Delays set from every recorded delay, as too few rows were followed
  long enough.

- n_values:

  Number of recorded values of each delay.

- min_rows:

  Fewest recorded delays to allow for censoring.

## Value

`NULL`, called for its messages.
