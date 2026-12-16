#' Default number of nodes for the time within the day of shared events
#' @keywords internal
.edt_default_nodes <- 5L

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
#'   with the nodes and their weights in two columns, and no rows for one
#'   node.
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
#' A row is scoped if an event of its pathway is unrecorded, shares its
#' time between two or more delays (a parent and children, or a root with
#' two children) and has recorded dates on two sides of it. The sides are
#' the part of the tree outside its subtree and each child's subtree. This
#' is `epidisttree_scoped()` in Stan.
#'
#' @inheritParams .edt_row_index
#' @param nodes Number of nodes. With `1` no row is scoped.
#' @return An integer vector, `1` for a scoped row and `0` otherwise.
#' @keywords internal
.edt_row_scope <- function(dates, g, st, nodes) {
  out <- rep(0L, nrow(dates))
  if (nodes < 2L || nrow(dates) == 0L) {
    return(out)
  }
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .edt_missing_date
  key <- paste(g, apply(obs, 1, paste, collapse = ""))
  first <- !duplicated(key)
  flag <- vapply(which(first), function(i) {
    return(as.integer(any(.edt_scoped_events(g[i], st, obs[i, ]))))
  }, integer(1))
  out <- flag[match(key, key[first])]
  return(as.integer(out))
}

#' Events of a pathway integrated over their time within the day
#'
#' @param g Pathway index.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param obs Logical vector of the recorded events.
#' @return A logical vector, with one value per event.
#' @keywords internal
.edt_scoped_events <- function(g, st, obs) {
  on <- st$active[g, ] == 1L
  up <- st$parent[g, ]
  kids <- function(e) {
    return(which(on & up == e))
  }
  subtree <- function(e) {
    return(c(e, unlist(lapply(kids(e), subtree))))
  }
  out <- rep(FALSE, length(obs))
  for (e in which(on & !obs)) {
    ch <- kids(e)
    shared <- if (up[e] == 0L) length(ch) >= 2L else length(ch) >= 1L
    if (!shared) {
      next
    }
    sides <- sum(vapply(ch, function(k) {
      return(any(obs[subtree(k)]))
    }, logical(1))) + any(obs[setdiff(seq_along(obs), subtree(e))])
    out[e] <- sides >= 2L
  }
  return(out)
}
