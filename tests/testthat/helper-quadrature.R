# Gauss-Legendre nodes for the within-day time of an event
#
# An event that has a parent and children has one time within its day,
# shared by the delay into it and the delays out of it. The likelihood
# integrates over that time with a Gauss-Legendre rule on `[0, 1)`. The
# weights follow the primary event distribution, so they are flat
# without growth and rise with `exp(rate * u)` with it.
#
ref_nodes <- function(n, pgrowth = NULL) {
  if (n == 1L) {
    x <- 0
    v <- 2
  } else {
    k <- seq_len(n - 1L)
    jac <- matrix(0, n, n)
    jac[cbind(k, k + 1L)] <- k / sqrt(4 * k^2 - 1)
    jac[cbind(k + 1L, k)] <- k / sqrt(4 * k^2 - 1)
    eig <- eigen(jac, symmetric = TRUE)
    ord <- order(eig$values)
    x <- eig$values[ord]
    v <- 2 * eig$vectors[1, ord]^2
  }
  u <- (x + 1) / 2
  glw <- v / 2
  n_s <- max(length(pgrowth), 1L)
  w <- matrix(glw, n_s, n, byrow = TRUE)
  if (!is.null(pgrowth)) {
    ddist <- .edt_primary(1)$ddist
    w <- t(vapply(pgrowth, function(r) {
      return(glw * ddist(u, min = 0, max = 1, r = r))
    }, numeric(n)))
    w <- w / rowSums(w)
  }
  return(list(u = u, glw = glw, w = w))
}

# Events whose time is shared by two or more delays
#
# An event with a parent and children, and a root with two or more
# children. The other events have one delay into or out of them, so the
# censored delay pmfs integrate over their time.
#
ref_shared <- function(g, st) {
  n_e <- ncol(st$active)
  on <- st$active[g, ] == 1L
  kids <- vapply(seq_len(n_e), function(e) {
    return(sum(on & st$parent[g, ] == e, na.rm = TRUE))
  }, numeric(1))
  root <- on & st$parent[g, ] == 0L
  root[is.na(root)] <- FALSE
  return(on & ((!root & kids >= 1L) | (root & kids >= 2L)))
}

# Delay probabilities between the times of two events
#
# For a delay out of an event at a node and into an event at a node, the
# probability of each lag in days and child node. A parent that is not
# shared has no node, and its time is integrated out by the primary
# event distribution. A child that is not shared falls in a day, and a
# shared child in a small interval around each node, so a lag of nearly
# zero is a difference of the distribution function rather than a
# density. Each is divided by its sum over the lags below `D`, which
# truncates the delay.
#
ref_qkernel <- function(family, dpars, D, nodes, parent, child,
                        pgrowth = NULL) {
  n_s <- length(dpars[[1]])
  Q <- length(nodes$u)
  if (!parent && !child) {
    pmf <- .edt_pmf(family, dpars, D, D, pgrowth)
    return(array(pmf, c(n_s, D, 1L, 1L)))
  }
  delay_dist <- epidist::epidist_family_dist(family)
  primary <- .edt_primary(pgrowth)
  half <- nodes$glw / 8
  Qp <- if (parent) Q else 1L
  Qc <- if (child) Q else 1L
  out <- array(0, c(n_s, D, Qp, Qc))
  days <- 0:(D - 1L)
  for (s in seq_len(n_s)) {
    ds <- lapply(dpars, function(x) x[s])
    pars_d <- delay_dist$args(stats::setNames(ds, delay_dist$dpars))
    cdf <- function(x) {
      x <- pmax(x, 0)
      if (parent) {
        return(do.call(delay_dist$p, c(list(x), pars_d)))
      }
      return(do.call(primarycensored::ppcens, c(
        list(
          q = x, pdist = delay_dist$p, pwindow = 1, L = 0, D = Inf,
          dprimary = primary$ddist,
          primary_args = lapply(primary$values, function(v) v[s]),
          check = FALSE
        ), pars_d
      )))
    }
    for (i in seq_len(Qp)) {
      from <- if (parent) nodes$u[i] else 0
      for (j in seq_len(Qc)) {
        if (child) {
          mid <- days + nodes$u[j] - from
          mass <- cdf(mid + half[j]) - cdf(mid - half[j])
          # Only the root's time follows the growth prior, so a child's
          # weight is the plain Gauss-Legendre weight.
          out[s, , i, j] <- nodes$glw[j] / (2 * half[j]) * mass
        } else {
          out[s, , i, j] <- cdf(days + 1 - from) - cdf(days - from)
        }
      }
      block <- out[s, , i, , drop = FALSE]
      out[s, , i, ] <- block / sum(block)
    }
  }
  return(out)
}

# Delay probabilities for one delay of an upward pass
#
# The daily pmf of `pars` when neither event shares its time between
# delays, and otherwise [ref_qkernel()] from `pars$qspec`, a list with the
# `family` of each delay, its `dpars`, `pgrowth` and a `cache`
# environment, which holds each kernel once.
#
ref_kernel <- function(pars, k, parent, child, D) {
  if (!parent && !child) {
    pmf <- pars$pmf[[k]][, seq_len(D), drop = FALSE]
    return(array(pmf, c(nrow(pmf), D, 1L, 1L)))
  }
  spec <- pars$qspec
  key <- paste(k, parent, child, D, length(pars$nodes$u))
  if (is.null(spec$cache[[key]])) {
    spec$cache[[key]] <- ref_qkernel(
      spec$family[k], spec$dpars[[k]], D, pars$nodes, parent, child,
      spec$pgrowth
    )
  }
  return(spec$cache[[key]])
}

# Events whose time is integrated over its place in the day: shared events
# that are unrecorded, with recorded dates on at least two sides of them.
# The sides are the part of the tree outside their subtree and each child's
# subtree. Every other event keeps the daily pmfs.
ref_scope <- function(g, st, obs) {
  sh <- ref_shared(g, st) & !obs
  kids <- function(e) {
    return(which(st$active[g, ] == 1L & st$parent[g, ] == e))
  }
  subtree <- function(e) {
    return(c(e, unlist(lapply(kids(e), subtree))))
  }
  for (e in which(sh)) {
    inside <- subtree(e)
    sides <- sum(vapply(kids(e), function(k) {
      return(any(obs[subtree(k)]))
    }, logical(1))) + any(obs[setdiff(seq_along(obs), inside)])
    sh[e] <- sides >= 2L
  }
  return(sh)
}

# The R likelihood with the time of the scoped events integrated over nodes.
ref_upward <- function(dates, g, tobs, tref, win, pars, st, D, entry = 0L,
                       ewin = win) {
  n_s <- NROW(pars$perror)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  D <- .edt_limits(D, st)
  span <- .edt_path_limit(st, D)[g]
  # The root can fall on any day of its window, up to the observation time.
  # A wrong date lets it fall far from every record.
  tc <- min(tref + win - 1L, tobs)
  lo <- min(tref, min(dates[obs]) - span)
  days <- lo:(max(tc, max(dates[obs])) + span)
  n <- length(days)
  pe <- .edt_event_matrix(pars$perror, n_s, length(dates))
  pmiss <- .edt_event_matrix(pars$pmiss, n_s, length(dates))
  evidence <- function(e) {
    kept <- 1 - pmiss[, e]
    if (obs[e]) {
      ev <- kept * pe[, e] * .edt_wrong(dates[e], days, tref, ewin, pars) *
        matrix(as.numeric(days <= tobs), n_s, n, byrow = TRUE)
      at <- which(days == dates[e])
      ev[, at] <- ev[, at] + kept * (1 - pe[, e])
    } else {
      ev <- outer(pmiss[, e], as.numeric(days <= tobs)) +
        matrix(as.numeric(days > tobs & e != entry), n_s, n, byrow = TRUE)
    }
    return(ev)
  }
  ord <- st$order[g, st$order[g, ] > 0]
  bel <- vector("list", length(dates))
  # With `pars$nodes` the events that share their time between delays carry
  # one message per node. Every other event has the one.
  shared <- if (is.null(pars$nodes) || length(pars$nodes$u) == 1L) {
    rep(FALSE, length(dates))
  } else {
    ref_scope(g, st, obs)
  }
  n_node <- function(e) {
    return(if (shared[e]) length(pars$nodes$u) else 1L)
  }
  ones <- function(e) {
    return(replicate(n_node(e), matrix(1, n_s, n), simplify = FALSE))
  }
  incoming <- lapply(seq_along(dates), ones)
  for (e in rev(ord[-1])) {
    ev <- evidence(e)
    bel[[e]] <- lapply(incoming[[e]], function(x) {
      return(ev * x)
    })
    k <- st$pdelay[g, e]
    p <- st$parent[g, e]
    kern <- ref_kernel(pars, k, shared[p], shared[e], D[k])
    msg <- lapply(seq_len(n_node(p)), function(i) {
      return(matrix(0, n_s, n))
    })
    for (i in seq_len(n_node(p))) {
      for (j in seq_len(n_node(e))) {
        for (d in 0:(D[k] - 1)) {
          if (d >= n) break
          idx <- seq_len(n - d)
          msg[[i]][, idx] <- msg[[i]][, idx] +
            kern[, d + 1, i, j] * bel[[e]][[j]][, idx + d]
        }
      }
    }
    incoming[[p]] <- Map(function(a, b) {
      return(a * b)
    }, incoming[[p]], msg)
  }
  r <- ord[1]
  root_prior <- .edt_root_weight(days, tref, win, pars)
  root_prior[, days > tc] <- 0
  evr <- evidence(r)
  bel[[r]] <- lapply(incoming[[r]], function(x) {
    return(evr * x * root_prior)
  })
  root_total <- 0
  for (i in seq_len(n_node(r))) {
    wi <- if (shared[r]) pars$nodes$w[, i] else 1
    root_total <- root_total + wi * rowSums(bel[[r]][[i]])
  }
  bel <- lapply(bel, function(b) {
    return(if (length(b) == 1L) b[[1]] else b)
  })
  lnorm <- .edt_cond_lnorm(pars, g, entry, st, D, win, tobs)
  return(list(
    loglik = log(root_total) - lnorm, lnorm = lnorm,
    grid = days, bel = bel, order = ord,
    obs = obs
  ))
}
