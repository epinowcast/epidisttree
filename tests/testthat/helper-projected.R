# The same simulation cut at `cut` and fully reported. The seed gives both
# the same people and true dates, so the final records of the people in the
# cut line list are matched on their true dates.
sim_cut_final <- function(seed, n, delays, dpars, cut, ...) {
  run <- function(obs_date) {
    withr::local_seed(seed)
    return(simulate_epidisttree(
      n, delays,
      dpars = dpars,
      start = as.Date("2025-01-01"), end = as.Date("2025-02-15"),
      pmiss = 0.2, perror = 0.05, obs_date = obs_date, pgrowth = 0.02, ...
    ))
  }
  early <- run(cut)
  final <- run(NULL)
  events <- setdiff(names(early$true), c("id", "pathway"))
  key <- function(x) {
    return(do.call(paste, c(unname(as.list(x[events])), sep = "|")))
  }
  # People with the same true dates cannot be told apart, so are left out.
  dup <- function(x) {
    return(duplicated(key(x)) | duplicated(key(x), fromLast = TRUE))
  }
  at <- match(key(early$true), key(final$true))
  stopifnot(!anyNA(at))
  keep <- !dup(early$true) & !dup(final$true)[at]
  early$observed <- early$observed[keep, ]
  at <- at[keep]
  truth <- vapply(events, function(e) {
    return(sum(!is.na(final$observed[[e]][at])))
  }, numeric(1))
  return(list(
    early = early$observed, truth = truth,
    final_date = max(unlist(final$true[events]), na.rm = TRUE)
  ))
}

sim_dpars <- list(
  onsetreport = list(mu = 1, sigma = 0.5),
  onsethosp = list(mu = 1.5, sigma = 0.5)
)
