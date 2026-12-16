# Reference likelihood of a line list record when the within-day time of
# each recorded event is given. Event times are continuous. A recorded
# date `d` that is correct puts the event at `d + u`, and a wrong date puts
# no constraint on it. Unrecorded events are integrated out numerically.
# The root falls uniformly in `win` days from 0. A delay has the density
# `dens[[k]]` of the edge into event `k + 1`, zero outside `(0, D)`.
#
# `parent[e]` is the parent of event `e`, `0` for the root, and events are
# in topological order.
latent_ref_given_u <- function(dates, u, parent, dens, win, pe, ewin = win) {
  n_e <- length(parent)
  rec <- which(!is.na(dates))
  total <- 0
  # Each recorded date is correct or wrong, as in the marginal likelihood.
  for (code in 0:(2^length(rec) - 1)) {
    correct <- rec[bitwAnd(code, 2^(seq_along(rec) - 1)) > 0]
    wrong <- setdiff(rec, correct)
    w <- prod(1 - pe[correct]) * prod(pe[wrong] / ewin)
    fixed <- rep(NA_real_, n_e)
    fixed[correct] <- dates[correct] + u[correct]
    total <- total + w * latent_ref_tree(fixed, parent, dens, win)
  }
  return(log(total))
}

# Density of the tree with some event times fixed and the rest integrated.
latent_ref_tree <- function(fixed, parent, dens, win) {
  n_e <- length(parent)
  kids <- function(e) which(parent == e)
  # Message into event `e` at time `s`: its subtree's density given `s`.
  below <- function(e, s) {
    out <- 1
    for (cc in kids(e)) {
      out <- out * edge(cc, s)
    }
    return(out)
  }
  # Density of the edge from the parent at time `s` to `cc`, with the
  # subtree of `cc`.
  edge <- function(cc, s) {
    f <- dens[[cc - 1L]]
    if (!is.na(fixed[cc])) {
      return(f(fixed[cc] - s) * below(cc, fixed[cc]))
    }
    reach <- attr(f, "D")
    g <- Vectorize(function(x) f(x - s) * below(cc, x))
    return(stats::integrate(
      g, s, s + reach,
      subdivisions = 400L, rel.tol = 1e-9, abs.tol = 0
    )$value)
  }
  if (!is.na(fixed[1])) {
    return((fixed[1] >= 0 && fixed[1] < win) / win * below(1, fixed[1]))
  }
  g <- Vectorize(function(x) below(1, x) / win)
  return(stats::integrate(
    g, 0, win,
    subdivisions = 400L, rel.tol = 1e-9, abs.tol = 0
  )$value)
}

# The same likelihood with each recorded event's time within its day
# integrated out, by Gauss-Legendre with `q` nodes for each. A wrong date
# does not use its time, so it is not integrated.
latent_ref_marginal <- function(dates, parent, dens, win, pe, ewin = win,
                                q = 12L) {
  quad <- latent_gauss(q)
  rec <- which(!is.na(dates))
  n_e <- length(parent)
  total <- 0
  for (code in 0:(2^length(rec) - 1)) {
    correct <- rec[bitwAnd(code, 2^(seq_along(rec) - 1)) > 0]
    wrong <- setdiff(rec, correct)
    w <- prod(1 - pe[correct]) * prod(pe[wrong] / ewin)
    nodes <- if (length(correct) == 0) {
      data.frame(row.names = 1L)
    } else {
      expand.grid(rep(list(seq_len(q)), length(correct)))
    }
    acc <- 0
    for (i in seq_len(nrow(nodes))) {
      fixed <- rep(NA_real_, n_e)
      weight <- 1
      for (j in seq_along(correct)) {
        fixed[correct[j]] <- dates[correct[j]] + quad$x[nodes[i, j]]
        weight <- weight * quad$w[nodes[i, j]]
      }
      acc <- acc + weight * latent_ref_tree(fixed, parent, dens, win)
    }
    total <- total + w * acc
  }
  return(log(total))
}

# Gauss-Legendre nodes and weights on [0, 1].
latent_gauss <- function(q) {
  i <- seq_len(q - 1L)
  b <- i / sqrt(4 * i^2 - 1)
  m <- matrix(0, q, q)
  m[cbind(i, i + 1L)] <- b
  m[cbind(i + 1L, i)] <- b
  e <- eigen(m, symmetric = TRUE)
  o <- order(e$values)
  return(list(
    x = (e$values[o] + 1) / 2,
    w = e$vectors[1, o]^2
  ))
}

# A lognormal delay truncated at `D` days, as a density with attribute `D`.
latent_lognormal <- function(mu, sigma, D) {
  z <- stats::plnorm(D, mu, sigma)
  f <- function(x) {
    return(ifelse(x > 0 & x < D, stats::dlnorm(x, mu, sigma) / z, 0))
  }
  attr(f, "D") <- D
  return(f)
}
