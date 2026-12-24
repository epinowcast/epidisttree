# Rscript turning-counts.R. How much recent data does each list of turning.R
# have? No fits. It describes the lists and is not part of the rules.
eval(parse("inst/dev/bench/turning.R"))
turn <- filter(kinds, grepl("^turn|^long", kind))

#' Share of onsets on each day with any date recorded by the last day
any_recorded <- function(k, n = 1e5) {
  d <- delay_sets[[k$delays]]
  W <- sum(k$days[[1]])
  vapply(seq_len(W), function(day) {
    time <- day + runif(n)
    by_end <- lapply(names(d$mean), function(e) {
      shape <- (d$mean[[e]] / d$sd[[e]])^2
      floor(time + rgamma(n, shape, shape / d$mean[[e]])) <= W
    })
    mean(runif(n) > 0.7 | (by_end[[1]] & runif(n) > 0.1) |
      (by_end[[2]] & runif(n) > 0.2))
  }, 1)
}

set.seed(1)
out <- lapply(seq_len(nrow(turn)), function(i) {
  k <- turn[i, ]
  share <- exp(true_curve(k))
  week <- length(share) - 0:6
  seen <- weighted.mean(any_recorded(k)[week], share[week])
  bind_rows(lapply(k$seeds[[1]], function(seed) {
    s <- simulate_kind(k, seed)
    recent <- s$people$onset > s$last - 7
    data.frame(
      kind = k$kind, seed, onsets_last_week = sum(recent),
      onset_recorded = sum(recent & !s$people$missing),
      first_recorded_last_two_weeks = sum(s$people$late),
      no_onset_date = sum(s$people$late & s$people$missing),
      share_with_any_date = round(seen, 2)
    )
  }))
}) |>
  bind_rows()
print(out, row.names = FALSE)
print(as.data.frame(summarise(
  out, across(-seed, mean),
  .by = kind
)), row.names = FALSE)
