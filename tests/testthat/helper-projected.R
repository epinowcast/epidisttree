# A fully reported line list, and the same people as they are known at `cut`:
# later events are not yet recorded, and people with nothing recorded are not
# yet in the list. `truth` counts the dates that those in the cut list end up
# with. A share `perror` of the dates known at `cut` is replaced by a day
# drawn uniformly from the window up to it.
sim_cut_final <- function(seed, n, delays, dpars, cut, perror = 0.05) {
  withr::local_seed(seed)
  first <- as.Date("2025-01-01")
  sim <- simulate_epidisttree(
    n, delays,
    dpars = dpars, start = first, end = as.Date("2025-02-15"),
    pmiss = 0.2, perror = 0, obs_date = NULL, pgrowth = 0.02
  )
  final <- sim$observed
  true <- sim$true[match(final$id, sim$true$id), ]
  events <- setdiff(names(true), c("id", "pathway"))
  early <- final
  days <- seq(first, cut, by = "day")
  for (e in events) {
    early[[e]][true[[e]] > cut] <- NA
    wrong <- which(!is.na(early[[e]]) & stats::runif(nrow(early)) < perror)
    early[[e]][wrong] <- sample(days, length(wrong), replace = TRUE)
  }
  listed <- rowSums(!is.na(early[events])) > 0
  truth <- vapply(events, function(e) {
    return(sum(!is.na(final[[e]][listed])))
  }, numeric(1))
  return(list(
    early = early[listed, ], truth = truth,
    final_date = max(unlist(sim$true[events]), na.rm = TRUE)
  ))
}

sim_dpars <- list(
  onsetreport = list(mu = 1, sigma = 0.5),
  onsethosp = list(mu = 1.5, sigma = 0.5)
)
