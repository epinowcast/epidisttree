# True probabilities as a named vector for plotting

A probability plotted once for every event takes each distinct true
value, and one plotted for each event takes that event's.

## Usage

``` r
.edt_prob_truth(true_values, cols, plotted)
```

## Arguments

- true_values:

  A data frame with `event` and the true values.

- cols:

  The plotted columns of the draws.

- plotted:

  Labels of the plotted parameters.

## Value

A named numeric vector.
