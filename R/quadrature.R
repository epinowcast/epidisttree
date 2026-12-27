#' Default number of nodes for the time within the day of shared events
#' @keywords internal
.edt_default_nodes <- 1L

#' Gauss-Legendre nodes on the unit interval
#'
#' @param n Number of nodes.
#' @return A list with the nodes `u` and their weights `glw`, which sum to
#'   one.
#' @keywords internal
.edt_quad_nodes <- function(n) {
  if (n == 1L) {
    return(list(u = 0.5, glw = 1))
  }
  k <- seq_len(n - 1L)
  jac <- matrix(0, n, n)
  jac[cbind(k, k + 1L)] <- k / sqrt(4 * k^2 - 1)
  jac[cbind(k + 1L, k)] <- k / sqrt(4 * k^2 - 1)
  eig <- eigen(jac, symmetric = TRUE)
  ord <- order(eig$values)
  return(list(
    u = (eig$values[ord] + 1) / 2, glw = eig$vectors[1, ord]^2
  ))
}

#' The number of nodes of a model's data
#' @param data An `epidist_tree_model`.
#' @return An integer.
#' @keywords internal
.edt_quad_of <- function(data) {
  n <- attr(data, "quad_nodes")
  return(if (is.null(n)) 1L else as.integer(n))
}

#' Stan code for the nodes of the time within the day
#'
#' @param n Number of nodes.
#' @return Stan code for the body of `epidisttree_quad_nodes()`, a matrix
#'   with a row for each node and its weight in two columns, and no rows for
#'   one node.
#' @keywords internal
.edt_quad_stan <- function(n) {
  if (n == 1L) {
    return("  return rep_matrix(0, 0, 2);")
  }
  nodes <- .edt_quad_nodes(n)
  num <- function(x) {
    return(toString(format(x, digits = 17)))
  }
  # Built from two columns, as a transposed array of row vectors is read
  # differently across Stan versions.
  return(sprintf(
    "  return append_col([%s]', [%s]');",
    num(nodes$u), num(nodes$glw)
  ))
}

#' Rows with an event integrated over its time within the day
#'
#' A row is a within-day row if an event of its pathway is unrecorded, shares
#' its time between two or more delays (a parent and children, or a root with
#' two children) and has recorded dates on two sides of it. The sides are the
#' part of the tree outside its subtree and each child's subtree. This is
#' `epidisttree_within_day()` in Stan.
#'
#' @inheritParams .edt_pathway_dates
#' @param nodes Number of nodes. With `1` there are no within-day rows.
#' @return An integer vector, `1` for a within-day row and `0` otherwise.
#' @keywords internal
.edt_row_within_day <- function(dates, g, st, nodes) {
  out <- rep(0L, nrow(dates))
  if (nodes < 2L || nrow(dates) == 0L) {
    return(out)
  }
  obs <- !is.na(.edt_pathway_dates(dates, g, st))
  key <- paste(g, apply(obs, 1, paste, collapse = ""))
  first <- !duplicated(key)
  flag <- vapply(which(first), function(i) {
    return(as.integer(any(.edt_within_day_events(g[i], st, obs[i, ]))))
  }, integer(1))
  out <- flag[match(key, key[first])]
  return(as.integer(out))
}

#' Events of a pathway integrated over their time within the day
#'
#' @param g Pathway index.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param obs Logical vector of the recorded events.
#' @param sides On how many sides an event needs recorded dates. The
#'   likelihood needs two, as with fewer the daily delays give the same
#'   probability. Draws of the dates need none, as the time is also shared
#'   with events that are not recorded.
#' @return A logical vector, with one value per event.
#' @keywords internal
.edt_within_day_events <- function(g, st, obs, sides = 2L) {
  on <- st$active[g, ] == 1L
  up <- st$parent[g, ]
  children <- function(e) {
    return(which(on & up == e))
  }
  subtree <- function(e) {
    return(c(e, unlist(lapply(children(e), subtree))))
  }
  out <- rep(FALSE, length(obs))
  for (e in which(on & !obs)) {
    ch <- children(e)
    shared <- if (up[e] == 0L) length(ch) >= 2L else length(ch) >= 1L
    if (!shared) {
      next
    }
    recorded <- sum(vapply(ch, function(k) {
      return(any(obs[subtree(k)]))
    }, logical(1))) + any(obs[setdiff(seq_along(obs), subtree(e))])
    out[e] <- recorded >= sides
  }
  return(out)
}

#' Nodes of the time within the day and their weights
#'
#' The weights of the nodes of a root follow the primary event
#' distribution, so they are flat without growth and rise with
#' `exp(rate * u)` with it. A child's weights are the plain Gauss-Legendre
#' weights.
#'
#' @param n Number of nodes.
#' @param pgrowth Growth rates, one per draw, or `NULL`.
#' @return A list with the nodes `u`, their plain weights `glw` and `w`, a
#'   draw by node matrix of the weights of a root.
#' @keywords internal
.edt_node_weights <- function(n, pgrowth = NULL) {
  nodes <- .edt_quad_nodes(n)
  n_s <- max(length(pgrowth), 1L)
  w <- matrix(nodes$glw, n_s, n, byrow = TRUE)
  if (!is.null(pgrowth)) {
    ddist <- .edt_primary(1)$ddist
    w <- t(vapply(pgrowth, function(r) {
      return(nodes$glw * ddist(nodes$u, min = 0, max = 1, r = r))
    }, numeric(n)))
    w <- w / rowSums(w)
  }
  return(list(u = nodes$u, glw = nodes$glw, w = w))
}

#' Delay probabilities between the times of two events
#'
#' For a delay out of an event at a node and into an event at a node, the
#' probability of each lag in days and child node. A parent that is not at
#' a node has its time integrated out by the primary event distribution. A
#' child that is not at a node falls in a day, and a child at a node in a
#' small interval around each node, so a lag of nearly zero is a
#' difference of the distribution function rather than a density. The nodes
#' of a day share out its exact probability. Each parent's row is divided by
#' its sum over the lags below `D`, which truncates the delay.
#' This is `epidisttree_node_kernel()` and `epidisttree_share_days()` in Stan.
#'
#' @param family Name of the delay's family.
#' @param dpars List of the delay's parameters, a vector of draws each.
#' @param D Maximum delay.
#' @param nodes Output of [.edt_node_weights()].
#' @param parent,child Whether the parent and child are at nodes.
#' @param pgrowth Growth rates of the primary event, or `NULL`.
#' @return A draw by lag by parent node by child node array.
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
  # `dpcens()` knows the family by its distribution function, so it is given
  # the original.
  p_exact <- if (family == "gengamma") .edt_pgengamma else delay_dist$p
  primary <- .edt_primary(pgrowth)
  half <- nodes$glw / 8
  Qp <- if (parent) Q else 1L
  Qc <- if (child) Q else 1L
  out <- array(0, c(n_s, D, Qp, Qc))
  days <- 0:(D - 1L)
  for (s in seq_len(n_s)) {
    ds <- lapply(dpars, function(x) x[s])
    pars_d <- delay_dist$args(stats::setNames(ds, delay_dist$dpars))
    # Probability that the lag is from `x` to `x + width`.
    mass <- function(x, width) {
      if (!parent) {
        return(do.call(primarycensored::dpcens, c(
          list(
            x = x, pdist = delay_dist$p, pwindow = 1, swindow = width,
            L = 0, D = Inf, dprimary = primary$ddist,
            primary_args = lapply(primary$values, function(v) v[s]),
            check = FALSE
          ), pars_d
        )))
      }
      p <- function(q, ...) {
        return(do.call(p_exact, c(list(pmax(q, 0)), pars_d, list(...))))
      }
      below <- p(x)
      out <- p(x + width) - below
      # A difference of values close to 1 loses the digits of a far tail.
      far <- below > 1 - 1e-4
      out[far] <- p(x[far], lower.tail = FALSE) -
        p(x[far] + width, lower.tail = FALSE)
      return(out)
    }
    for (i in seq_len(Qp)) {
      from <- if (parent) nodes$u[i] else 0
      day <- mass(days - from, 1)
      if (child) {
        near <- vapply(seq_len(Qc), function(j) {
          return(mass(days + nodes$u[j] - from - half[j], 2 * half[j]))
        }, numeric(D))
        # The nodes miss some of a day over which the density changes fast, so
        # they share out the day's exact probability. Rounding can take a
        # value below 0.
        near <- matrix(pmax(near, 0), D)
        total <- rowSums(near)
        out[s, , i, ] <- near * ifelse(total > 0, day / total, 0)
      } else {
        out[s, , i, 1] <- day
      }
      block <- out[s, , i, , drop = FALSE]
      out[s, , i, ] <- block / sum(block)
    }
  }
  return(out)
}

#' Distribution function of a generalised gamma delay
#'
#' In the Stacy form of `flexsurv::pgengamma.orig()`, whose upper tail is
#' one minus the distribution function and so rounds to 0 at a long delay.
#'
#' @param q Delays, 0 or more.
#' @param shape,scale,k Parameters of the Stacy form.
#' @param lower.tail,log.p As in [stats::pgamma()].
#' @return A numeric vector.
#' @keywords internal
.edt_pgengamma <- function(q, shape, scale = 1, k, lower.tail = TRUE,
                           log.p = FALSE) {
  return(stats::pgamma(
    (pmax(q, 0) / scale)^shape, k,
    lower.tail = lower.tail, log.p = log.p
  ))
}

#' Delay probabilities for one delay of an upward pass
#'
#' The daily pmf of `pars` when neither event is at a node, and otherwise
#' [.edt_qkernel()] from `pars$qspec`, a list with the `family` of each
#' delay, its `dpars`, `pgrowth` and a `cache` environment, which holds
#' each kernel once.
#'
#' @param pars Parameters as in [.edt_row()], with `nodes` and `qspec`.
#' @param k The delay.
#' @param parent,child Whether the parent and child are at nodes.
#' @param D Maximum delay of the delay.
#' @return A draw by lag by parent node by child node array.
#' @keywords internal
.edt_kernel_of <- function(pars, k, parent, child, D) {
  if (!parent && !child) {
    pmf <- pars$pmf[[k]][, seq_len(D), drop = FALSE]
    return(array(pmf, c(nrow(pmf), D, 1L, 1L)))
  }
  spec <- pars$qspec
  key <- paste(
    k, parent, child, D, length(pars$nodes$u),
    rlang::hash(list(spec$dpars[[k]], spec$pgrowth))
  )
  if (is.null(spec$cache[[key]])) {
    spec$cache[[key]] <- .edt_qkernel(
      spec$family[k], spec$dpars[[k]], D, pars$nodes, parent, child,
      spec$pgrowth
    )
  }
  return(spec$cache[[key]])
}

#' Add the nodes of the time within the day to a row's parameters
#'
#' Only rows with an event that [.edt_within_day_events()] integrates get them.
#' The number of nodes is the `quad_nodes` of the fit, or that of
#' `.edt_latent_nodes` for a latent time model.
#'
#' @param rw A row, from [.edt_prep_row()] or [.edt_row_pathways()].
#' @param prep A `brmsprep` object.
#' @param cache An environment of delay pmfs, as for [.edt_row_pars()].
#' @param sides As in [.edt_within_day_events()].
#' @return `rw`, with `nodes` and `qspec` added to its parameters where they
#'   apply.
#' @keywords internal
.edt_node_pars <- function(rw, prep, cache = .edt_cache_of(prep),
                           sides = 2L) {
  info <- .edt_family_info(prep)
  n <- as.integer(info$r_nodes %||% info$quad_nodes %||% 1L)
  obs <- rw$st$active[rw$g, ] == 1L & !is.na(rw$dates)
  if (n < 2L || !any(.edt_within_day_events(rw$g, rw$st, obs, sides))) {
    return(rw)
  }
  spec <- info$spec
  pars <- rw$pars
  pars$nodes <- .edt_node_weights(n, pars$pgrowth)
  pars$nodes$sides <- sides
  pars$qspec <- list(
    family = info$delays$dist,
    dpars = lapply(spec$delay, function(x) {
      return(lapply(x, function(d) .edt_get_dpar(prep, d, rw$row)))
    }),
    pgrowth = pars$pgrowth,
    cache = .edt_kernel_cache(cache)
  )
  rw$pars <- pars
  return(rw)
}

#' The environment that keeps the kernels of a call
#' @param cache An environment of delay pmfs, or `NULL`.
#' @return An environment.
#' @keywords internal
.edt_kernel_cache <- function(cache) {
  if (is.null(cache)) {
    return(new.env())
  }
  if (is.null(cache$kernels)) {
    cache$kernels <- new.env()
  }
  return(cache$kernels)
}
