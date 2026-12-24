# Rscript decline-prior.R. With no fit, where does the prior of each curve put
# the onset of someone first recorded in the last two weeks of a decline?
#
# Growth before the last two weeks is held near -0.05 a day, as the people with
# onsets then tell the model about it. Only the prior says what the curve does
# after that. "whole" holds the average over days 0 to 75. "halves" holds the
# averages over days 0 to 37 and 38 to 75. Each is held to an sd of 0.005.
# The onset is that of a person with only a report date, on each of the last 14
# days in turn, at the true delays. Its mean under a draw of the curve is
# compared with that under the true curve. Negative is too early. Draws of the
# curve are not weighted by how well they explain that person's date.
eval(parse("inst/dev/bench/decline.R"))
set.seed(1)
sim <- simulate_list(lists[1])
n <- 4000
truth <- -0.05 * (0:(days - 1))
held <- list(whole = list(1:75), halves = list(1:37, 38:75))

basis <- lapply(setNames(nm = names(curves)), function(v) {
  d <- suppressWarnings(suppressMessages(model_data(sim, v)))
  a <- suppressWarnings(suppressMessages(run(d, v, brms::make_standata)))
  i <- as.integer(a$edt_grid)
  stopifnot(length(i) == days)
  slope <- if (is.null(a$Xs_lroot)) {
    a$X_lroot[, colnames(a$X_lroot) != "Intercept", drop = FALSE]
  } else {
    a$Xs_lroot
  }
  sds <- as.numeric(unlist(a[grep("^edt_growth_sd_", names(a))]))
  stopifnot(length(sds) == ncol(slope))
  list(
    slope = unname(slope[i, , drop = FALSE]), sds = sds,
    bend = if (v %in% c("S", "V")) unname(a$Zs_lroot_1_1[i, , drop = FALSE]),
    size = if (v == "V") 0.25 / growth_size(unclass(a))
  )
})

# Draws of the coefficients given the held growth. For S the sd of the bends is
# drawn first, and its draws are weighted by the density of what is held.
draw_curves <- function(b, windows) {
  p <- ncol(b$slope) + if (is.null(b$bend)) 0 else ncol(b$bend)
  x <- cbind(b$slope, b$bend)
  grow <- diff(x)
  A <- t(vapply(windows, \(w) colMeans(grow[w, , drop = FALSE]), numeric(p)))
  if (p == 1) A <- matrix(A, ncol = 1)
  y <- rep(-0.05, length(windows))
  one <- function(size) {
    s <- c(b$sds, rep(size, p - length(b$sds)))^2
    S <- A %*% (s * t(A)) + diag(0.005^2, length(y))
    K <- (s * t(A)) %*% solve(S)
    z <- rnorm(p, 0, sqrt(s))
    e <- rnorm(length(y), 0, 0.005)
    list(
      beta = z + K %*% (y - A %*% z - e),
      log_weight = -0.5 * (determinant(S)$modulus + sum(y * solve(S, y)))
    )
  }
  size <- if (is.null(b$bend)) {
    rep(NA, n)
  } else if (is.null(b$size)) {
    abs(rnorm(n))
  } else {
    rep(b$size, n)
  }
  out <- lapply(size, one)
  w <- vapply(out, \(o) as.numeric(o$log_weight), 1)
  keep <- sample(n, n, TRUE, prob = exp(w - max(w)))
  x %*% vapply(out[keep], \(o) as.numeric(o$beta), numeric(p))
}

shape <- (true_mean[["report"]] / true_sd[["report"]])^2
rate <- shape / true_mean[["report"]]
mean_onset <- function(lq) {
  p <- exp(lq - max(lq))
  mean(vapply(76:89, function(day) {
    delay <- day - (0:day)
    f <- pgamma(delay + 1, shape, rate) - pgamma(delay, shape, rate)
    w <- p[seq_len(day + 1)] * f
    sum(w * (0:day)) / sum(w)
  }, 1))
}
at <- mean_onset(truth)
q <- function(x) sprintf("%.2f (%.2f to %.2f)", median(x), quantile(x, .05), quantile(x, .95))
cat("RESULT flat curve shift", round(mean_onset(0 * truth) - at, 1), "days\n")
for (h in names(held)) {
  for (v in names(basis)) {
    lq <- draw_curves(basis[[v]], held[[h]])
    before <- (lq[76, ] - lq[1, ]) / 75
    after <- (lq[90, ] - lq[76, ]) / 14
    shift <- apply(lq, 2, mean_onset) - at
    cat(
      "RESULT", h, v, "| growth before", q(before), "| in the last 14 days",
      q(after), "| onset shift, days", q(shift), "mean",
      round(mean(shift), 1), "| more than 4 days early",
      round(mean(shift < -4), 2), "\n"
    )
  }
}
