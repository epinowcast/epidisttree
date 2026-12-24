# Messages from a belief with few values

Messages from a belief with few values

## Usage

``` r
.edt_run_messages(msg, k, b, from)
```

## Arguments

- msg:

  List of draw by day matrices to add the messages to, one for each
  parent node.

- k:

  Array of draws, lags and parent nodes of the kernel.

- b:

  Draw by day matrix of the belief.

- from:

  The first day of each run of days on which `b` does not change.

## Value

`msg` with the messages added.
