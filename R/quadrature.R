#' Gauss-Legendre nodes for the within-day time of an event
#'
#' An event that has a parent and children has one time within its day,
#' shared by the delay into it and the delays out of it. The likelihood
#' integrates over that time with a Gauss-Legendre rule on `[0, 1)`. The
#' weights follow the primary event distribution, so they are flat
#' without growth and rise with `exp(rate * u)` with it.
#'
#' @param n Number of nodes.
#' @param pgrowth Optional vector of growth rates, one per draw.
#' @return A list with the nodes `u`, the Gauss-Legendre weights `glw` and
#'   `w`, a draw by node matrix of weights that sum to one over the nodes.
#' @keywords internal
.edt_nodes <- function(n, pgrowth = NULL) {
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

#' Events whose time is shared by two or more delays
#'
#' An event with a parent and children, and a root with two or more
#' children. The other events have one delay into or out of them, so the
#' censored delay pmfs integrate over their time.
#'
#' @inheritParams .edt_upward
#' @return A logical vector with one value per event.
#' @keywords internal
.edt_shared <- function(g, st) {
  n_e <- ncol(st$active)
  on <- st$active[g, ] == 1L
  kids <- vapply(seq_len(n_e), function(e) {
    return(sum(on & st$parent[g, ] == e, na.rm = TRUE))
  }, numeric(1))
  root <- on & st$parent[g, ] == 0L
  root[is.na(root)] <- FALSE
  return(on & ((!root & kids >= 1L) | (root & kids >= 2L)))
}

#' Delay probabilities between the times of two events
#'
#' For a delay out of an event at a node and into an event at a node, the
#' probability of each lag in days and child node. A parent that is not
#' shared has no node, and its time is integrated out by the primary
#' event distribution. A child that is not shared falls in a day, and a
#' shared child in a small interval around each node, so a lag of nearly
#' zero is a difference of the distribution function rather than a
#' density. Each is divided by its sum over the lags below `D`, which
#' truncates the delay.
#'
#' @param family Delay family name.
#' @param dpars A list of vectors of the delay's parameters, in family order.
#' @param D Maximum delay.
#' @param nodes The list from [.edt_nodes()].
#' @param parent,child Whether the parent and the child are shared.
#' @param pgrowth Optional vector of growth rates, one per draw.
#' @return An array with draws, lags `0` to `D - 1`, parent nodes and child
#'   nodes (one each for an event that is not shared).
#' @keywords internal
.edt_qkernel <- function(family, dpars, D, nodes, parent, child,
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

#' Delay probabilities for one delay of an upward pass
#'
#' The daily pmf of `pars` when neither event shares its time between
#' delays, and otherwise [.edt_qkernel()] from `pars$qspec`, a list with the
#' `family` of each delay, its `dpars`, `pgrowth` and a `cache`
#' environment, which holds each kernel once.
#'
#' @inheritParams .edt_upward
#' @param k Delay index.
#' @param parent,child Whether the events are shared.
#' @param D Maximum delay of the delay.
#' @return An array with draws, lags, parent nodes and child nodes.
#' @keywords internal
.edt_upward_kernel <- function(pars, k, parent, child, D) {
  if (!parent && !child) {
    pmf <- pars$pmf[[k]][, seq_len(D), drop = FALSE]
    return(array(pmf, c(nrow(pmf), D, 1L, 1L)))
  }
  spec <- pars$qspec
  key <- paste(k, parent, child, D, length(pars$nodes$u))
  if (is.null(spec$cache[[key]])) {
    spec$cache[[key]] <- .edt_qkernel(
      spec$family[k], spec$dpars[[k]], D, pars$nodes, parent, child,
      spec$pgrowth
    )
  }
  return(spec$cache[[key]])
}
