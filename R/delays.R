#' Specify the delays between events in a line list
#'
#' Describes which events follow which. Each row is a delay from the event
#' `from` to the event `to`. Within a pathway the delays must form a tree
#' with a single root event (for example onset), so that every other event
#' has exactly one preceding event.
#'
#' Pathways only say which events can happen to an individual. Individuals
#' who are never hospitalised, for example, have no hospitalisation event and
#' their outcome follows onset directly. A delay that applies to several
#' pathways has one set of parameters. Differences between pathways, or any
#' other covariate, go in the `brms` formula of the delay's parameters, for
#' example `muhd ~ pathway`. This replaces the separate per-group delays of
#' `chronofix`.
#'
#' The delays' distribution families are set when fitting, as in `epidist`.
#' The `family` of [epidist::epidist()] is shared by every delay, and
#' [epidisttree_family()] gives some delays a different family.
#'
#' Each delay gets its own distributional parameters, named after the delay.
#' The first delay uses the plain names (`mu`, `sigma` for a lognormal), so
#' it is the delay [epidist::epidist()] treats as the main one. Later delays
#' append their `name`, so a lognormal delay named `hd` has `muhd` and
#' `sigmahd`.
#'
#' @param from,to Character vectors of event names. They must match columns
#'   of the line list.
#' @param pathway Optional list (or vector) giving, for each delay, the
#'   pathways it applies to. `NULL` means a single pathway with every delay.
#' @param name Optional names of the delays, used by [epidisttree_family()]
#'   and to suffix the distributional parameters of every delay but the
#'   first. Lower case letters only. Defaults to the letters of
#'   `paste0(from, to)`.
#' @return A data frame of class `epidisttree_delays`.
#' @family delays
#' @export
#' @examples
#' epidisttree_delays(
#'   from = c("onset", "onset", "hosp"),
#'   to = c("report", "hosp", "death")
#' )
epidisttree_delays <- function(from, to, pathway = NULL, name = NULL) {
  assert_character(from, any.missing = FALSE, min.len = 1)
  assert_character(to, any.missing = FALSE, len = length(from))
  if (is.null(name)) {
    name <- .edt_name_key(paste0(from, to))
  }
  assert_character(name, len = length(from), any.missing = FALSE)
  if (!all(grepl("^[a-z]+$", name[-1]))) {
    cli_abort("Delay {.arg name}s must be lower case letters only.")
  }
  if (anyDuplicated(name)) {
    cli_abort("Delay {.arg name}s must be unique.")
  }
  if (is.null(pathway)) {
    pathway <- rep(list("all"), length(from))
  }
  if (!is.list(pathway)) {
    pathway <- as.list(pathway)
  }
  assert_list(pathway, len = length(from))
  delays <- data.frame(
    from = from, to = to, name = name, stringsAsFactors = FALSE
  )
  delays$pathway <- lapply(pathway, as.character)
  class(delays) <- c("epidisttree_delays", "data.frame")
  .edt_delay_structure(delays)
  return(delays)
}

#' Choose the families of the delays and of wrong dates
#'
#' The `family` of [epidist::epidist()] is shared by every delay.
#' `epidisttree_family()` gives some delays a different family, by the delay
#' names of [epidisttree_delays()], and sets the error family: where a wrong
#' date falls. It returns `family` as a normal `brms` family that
#' [epidist::epidist()] accepts. The families of the named delays are kept
#' in its `delay_families` element and the error family in `error`.
#'
#' The error families are `"uniform"` (the default), over the row's root
#' window, and the kernels `"laplace"` (scale `errorscale`) and `"normal"`
#' (standard deviation `errorsd`), centred on the true date. A kernel
#' extends to where it falls below 1% of its peak at the 90th percentile of
#' the prior on its scale, 27 (Laplace) or 18 (normal) days under the
#' default priors, so it is usually mixed with `"uniform"`. The model
#' article gives the formulas.
#'
#' Several error families form a mixture, as in [brms::mixture()], such as
#' `error = c("uniform", "laplace")`. Each family but the first has a
#' mixing weight named after it, such as `errorthetalaplace`, on the scale
#' of a softmax with the first family as reference. The kernel parameters
#' and mixing weights take formulas, such as
#' `brms::bf(mu ~ 1, errorthetalaplace ~ site)`. Each error family can
#' appear once.
#'
#' Any family that [epidist::epidist()] supports and `primarycensored`
#' implements can be used: [brms::lognormal()], `Gamma(link = "log")`,
#' [brms::weibull()], [brms::exponential()] or [epidist::gengamma()].
#' Character names (`"lognormal"`, `"gamma"`, ...) are also accepted.
#'
#' @param family The family of the first delay, and of every delay not
#'   named in `...`.
#' @param ... Families of other delays, named by delay. The first delay
#'   cannot be named here, as it takes `family`.
#' @param error The error family, or several for a mixture: any of
#'   `"uniform"` (the default), `"laplace"` and `"normal"`.
#' @return A `brmsfamily` with `delay_families` and `error` elements.
#' @family family
#' @export
#' @examples
#' delays <- epidisttree_delays(
#'   from = c("onset", "onset", "hosp"),
#'   to = c("report", "hosp", "death")
#' )
#' # Gamma delays, except a Weibull delay from hospitalisation to death.
#' epidisttree_family(Gamma(link = "log"), hospdeath = brms::weibull())
#'
#' # Wrong dates near the true date or uniform over the window.
#' epidisttree_family(error = c("uniform", "laplace"))
#'
#' # The distributions of a chronofix delay map, one per delay.
#' delay_map <- data.frame(
#'   from = c("onset", "onset", "hosp"),
#'   to = c("report", "hosp", "death"),
#'   distribution = c("gamma", "log-normal", "gamma")
#' )
#' delays <- as_epidisttree_delays(delay_map)
#' dist <- sub("log-normal", "lognormal", delay_map$distribution)
#' do.call(
#'   epidisttree_family,
#'   c(list(dist[1]), stats::setNames(as.list(dist[-1]), delays$name[-1]))
#' )
epidisttree_family <- function(family = brms::lognormal(), ...,
                               error = "uniform") {
  .edt_check_error(error)
  overrides <- list(...)
  if (length(overrides) > 0) {
    nms <- names(overrides)
    if (is.null(nms) || !all(nzchar(nms))) {
      cli_abort("Families in {.arg ...} must be named by delay.")
    }
    if (anyDuplicated(nms)) {
      cli_abort("Delay names in {.arg ...} must be unique.")
    }
  }
  family <- .edt_brmsfamily(family)
  .edt_family(family)
  overrides <- lapply(overrides, function(f) {
    f <- .edt_brmsfamily(f)
    .edt_family(f)
    return(f)
  })
  family$delay_families <- overrides
  family$error <- error
  return(family)
}

#' The error families
#' @return The names of the error families, in the order Stan numbers them.
#' @keywords internal
.edt_error_kinds <- function() {
  return(c("uniform", names(.edt_error_kernels())))
}

#' The error kernels
#'
#' The one list of what sets each kernel apart.
#' @return A list named by kernel. Each has its `size`, the name of its scale
#'   parameter, its `reach`, the shift in units of that scale where its weight
#'   falls to 1% of its peak, and `log_weight`, a function of the scales `s`
#'   and shifts `k` that gives a scale by shift matrix.
#' @keywords internal
.edt_error_kernels <- function() {
  return(list(
    laplace = list(
      size = "errorscale", reach = log(100),
      log_weight = function(s, k) -outer(1 / s, k)
    ),
    normal = list(
      size = "errorsd", reach = sqrt(2 * log(100)),
      log_weight = function(s, k) -outer(1 / (2 * s^2), k^2)
    )
  ))
}

#' Scale parameters of the error kernels
#' @param error Error families, as in [epidisttree_family()].
#' @return The name of the scale parameter of each kernel in `error`, named
#'   by kernel.
#' @keywords internal
.edt_kernel_sizes <- function(error = .edt_error_kinds()) {
  kernels <- .edt_error_kernels()
  return(vapply(
    kernels[intersect(names(kernels), error)], `[[`, character(1), "size"
  ))
}

#' Check an error family
#' @param error The `error` argument of [epidisttree_family()].
#' @return `error`, invisibly. It errors when `error` is not one or more
#'   distinct error families.
#' @keywords internal
.edt_check_error <- function(error) {
  assert_character(error, min.len = 1, any.missing = FALSE)
  assert_subset(error, .edt_error_kinds(), .var.name = "error")
  if (anyDuplicated(error)) {
    cli_abort("Each family in {.arg error} can appear once.")
  }
  return(invisible(error))
}

#' Convert a `chronofix` delay map to `epidisttree` delays
#'
#' In a `chronofix` delay map the groups in one row share a delay, and groups
#' in separate rows each have their own. Here a delay that runs between the
#' same events is one delay for all of its pathways, whichever rows they came
#' from. Put pathway differences in its formula (for example
#' `mu ~ 0 + pathway`).
#'
#' The delay map's `distribution` column is not used, as the families are
#' set when fitting. Pass them to [epidist::epidist()] with
#' [epidisttree_family()], as in its examples.
#'
#' @param delay_map A `chronofix` delay map with columns `from` and `to`,
#'   and optionally `group` and `distribution`.
#' @return A [epidisttree_delays()] object.
#' @family delays
#' @export
#' @examples
#' delay_map <- data.frame(
#'   from = c("onset", "onset", "onset", "hosp"),
#'   to = c("report", "report", "hosp", "death"),
#'   group = c("community", "hospital", "hospital", "hospital"),
#'   distribution = "gamma"
#' )
#' as_epidisttree_delays(delay_map)
as_epidisttree_delays <- function(delay_map) {
  assert_data_frame(delay_map)
  assert_names(names(delay_map), must.include = c("from", "to"))
  group <- if ("group" %in% names(delay_map)) {
    lapply(delay_map$group, as.character)
  } else {
    rep(list("all"), nrow(delay_map))
  }
  key <- paste(delay_map$from, delay_map$to)
  keys <- unique(key)
  idx <- match(keys, key)
  return(epidisttree_delays(
    from = delay_map$from[idx], to = delay_map$to[idx],
    pathway = lapply(keys, function(k) {
      return(unique(unlist(group[key == k])))
    })
  ))
}

#' A family as a `brms` family
#'
#' Used by [epidisttree_family()], which must attach `delay_families` and
#' `error` to the family. A name or a function cannot hold them, so this
#' calls a family function, and builds a family name or a `stats` family
#' with [brms::brmsfamily()]. The name `"gengamma"` gives
#' [epidist::gengamma()]. A `brms` or custom family is returned unchanged.
#' @param family A family object, family function or name.
#' @return A `brmsfamily`, or `family` unchanged when it is a custom family.
#' @keywords internal
.edt_brmsfamily <- function(family) {
  if (is.function(family)) {
    family <- family()
  }
  if (is.character(family)) {
    if (identical(family, "gengamma")) {
      return(epidist::gengamma())
    }
    return(brms::brmsfamily(family))
  }
  if (!inherits(family, "family") || inherits(family, "brmsfamily")) {
    return(family)
  }
  return(brms::brmsfamily(family$family, link = family$link))
}

#' Resolve a delay family through `epidist`
#'
#' Uses [epidist::epidist_family()] to give the family its `epidist`
#' distributional parameters, links and Stan parameterisation.
#' @param family A family object, family function or name.
#' @return An `epidist` family.
#' @keywords internal
.edt_family <- function(family) {
  if (is.list(family) && !is.null(family$param)) {
    return(family)
  }
  if (is.list(family)) {
    family$delay_families <- NULL
  }
  fam <- epidist::epidist_family(NULL, family)
  name <- .edt_family_name(fam)
  id <- tryCatch(
    primarycensored::pcd_stan_dist_id(name),
    error = function(e) {
      return(NA)
    }
  )
  if (is.na(id) || !.edt_positive_family(fam)) {
    works <- .edt_supported_families()
    cli_abort(c(
      if (is.na(id)) {
        "{.val {name}} is not a delay family {.pkg primarycensored} supports."
      } else {
        "{.val {name}} cannot be a delay family, as it does not cover all
        positive times."
      },
      i = "The families that work are {.val {works}}."
    ))
  }
  fam$pcd_id <- id
  return(fam)
}

#' Whether a family covers all positive times and no others
#' @param family A `brms` or custom family.
#' @return `TRUE` or `FALSE`, from the bounds `brms` keeps in the family.
#' @keywords internal
.edt_positive_family <- function(family) {
  return(identical(as.numeric(family$ybounds), c(0, Inf)))
}

#' Names of the families a delay can have
#'
#' Those `primarycensored` has a Stan function for, `epidist` can resolve and
#' [.edt_positive_family()] accepts.
#' @return A character vector.
#' @keywords internal
.edt_supported_families <- function() {
  dists <- primarycensored::pcd_distributions
  known <- unique(c(dists$name, dists$aliases))
  works <- vapply(known, function(name) {
    fam <- tryCatch(
      suppressMessages(suppressWarnings(epidist::epidist_family(NULL, name))),
      error = function(e) NULL
    )
    return(!is.null(fam) && .edt_positive_family(fam))
  }, logical(1))
  return(sort(known[works]))
}

#' Lower case letters of a name
#'
#' Used to build delay and parameter names, which must be lower case
#' letters only.
#' @param x Character vector.
#' @return `x` in lower case with everything but letters removed.
#' @keywords internal
.edt_name_key <- function(x) {
  return(gsub("[^a-z]", "", tolower(x)))
}

#' The family of each delay
#'
#' `family` is the family of every delay, except those named in its
#' `delay_families` element (see [epidisttree_family()]).
#' @param family A family, or the output of [epidisttree_family()].
#' @param delays A `epidisttree_delays` object.
#' @return A list with the resolved family of each delay.
#' @keywords internal
.edt_delay_families <- function(family, delays) {
  overrides <- if (is.list(family)) family$delay_families
  out <- rep(list(.edt_family(family)), nrow(delays))
  if (length(overrides) == 0) {
    return(out)
  }
  nms <- names(overrides)
  if (delays$name[1] %in% nms) {
    cli_abort(c(
      "{.fn epidisttree_family} cannot name the first delay,
       {.val {delays$name[1]}}.",
      i = "Its family is the first argument of {.fn epidisttree_family}."
    ))
  }
  unknown <- setdiff(nms, delays$name)
  if (length(unknown) > 0) {
    cli_abort(c(
      "{.fn epidisttree_family} names delays that are not in the model:
       {.val {unknown}}.",
      i = "The delays are {.val {delays$name}}."
    ))
  }
  out[match(nms, delays$name)] <- lapply(overrides, .edt_family)
  return(out)
}

#' Give each delay its family
#' @param delays A `epidisttree_delays` object.
#' @param families A list with the resolved family of each delay, from
#'   [.edt_delay_families()].
#' @return `delays` with the family name in `dist` and the family in
#'   `family`.
#' @keywords internal
.edt_set_families <- function(delays, families) {
  delays$dist <- vapply(families, .edt_family_name, character(1))
  delays$family <- families
  return(delays)
}

#' Name of a delay family
#' @param family A family object.
#' @return The family name, or the custom family's name.
#' @keywords internal
.edt_family_name <- function(family) {
  if (identical(family$family, "custom")) {
    return(family$name)
  }
  return(family$family)
}

#' Distributional parameter names of each delay
#' @param delays A `epidisttree_delays` object.
#' @return A list with, per delay, its parameter names in family order.
#' @keywords internal
.edt_delay_dpars <- function(delays) {
  if (is.null(delays$family)) {
    cli_abort(c(
      "The delays have no families yet.",
      i = "They are set by the {.arg family} of {.fn epidist::epidist}."
    ))
  }
  suffix <- c("", delays$name[-1])
  return(lapply(seq_len(nrow(delays)), function(k) {
    return(paste0(delays$family[[k]]$dpars, suffix[k]))
  }))
}

#' Default priors of each delay, from `epidist`
#'
#' Takes [epidist::epidist_family_prior()] for each delay's family and
#' renames its parameters to the delay's. Parameters it gives no prior take
#' the defaults in [.edt_priors()].
#' @param delays A `epidisttree_delays` object.
#' @return A `brmsprior`.
#' @keywords internal
.edt_delay_priors <- function(delays) {
  out <- list()
  dpars <- .edt_delay_dpars(delays)
  defaults <- .edt_priors()
  for (k in seq_len(nrow(delays))) {
    fam <- delays$family[[k]]
    p <- epidist::epidist_family_prior(fam, brms::bf(mu ~ 1))
    base <- fam$dpars
    have <- if (is.null(p)) {
      character(0)
    } else {
      ifelse(nzchar(p$dpar), p$dpar, "mu")
    }
    extra <- lapply(setdiff(base, have), function(dp) {
      return(brms::prior_string(
        if (dp == "mu") defaults$delay_mu else defaults$delay_other,
        class = "Intercept", dpar = if (dp == "mu") "" else dp
      ))
    })
    p <- Reduce(`+`, c(if (!is.null(p)) list(p), extra))
    dp <- ifelse(nzchar(p$dpar), p$dpar, "mu")
    renamed <- dpars[[k]][match(dp, base)]
    p$dpar <- ifelse(renamed == "mu", "", renamed)
    out[[k]] <- p
  }
  return(Reduce(`+`, out))
}

#' `brms` parameters of a delay family from its mean and sd
#' @param family Family name.
#' @param mean,sd Mean and standard deviation.
#' @return A named list of the family's parameters, or `NULL` for a family
#'   whose parameters the mean and standard deviation do not fix.
#' @keywords internal
.edt_from_moments <- function(family, mean, sd) {
  return(switch(family,
    lognormal = {
      log_sd <- sqrt(log(1 + (sd / mean)^2))
      list(mu = log(mean) - log_sd^2 / 2, sigma = log_sd)
    },
    gamma = list(mu = mean, shape = (mean / sd)^2),
    weibull = list(mu = mean, shape = .edt_weibull_shape(sd / mean)),
    exponential = list(mu = mean),
    NULL
  ))
}

#' Weibull shape from a coefficient of variation
#'
#' The coefficient of variation falls as the shape rises, so the shape is
#' the root of its log difference from `cv`. The search is on the log of the
#' shape and widens until it brackets the root, so it covers every positive
#' `cv`.
#' @param cv Coefficient of variation, above zero.
#' @return The Weibull shape.
#' @keywords internal
.edt_weibull_shape <- function(cv) {
  if (!is.finite(cv) || cv <= 0) {
    cli_abort(c(
      "A Weibull delay needs a positive mean and standard deviation.",
      i = "Its coefficient of variation is {.val {cv}}."
    ))
  }
  log_cv <- function(log_k) {
    k <- exp(log_k)
    # The variance ratio is far from one for small shapes and near it for
    # large ones, so each end is computed on a scale that does not overflow
    # or lose its digits.
    ratio <- lgamma(1 + 2 / k) - 2 * lgamma(1 + 1 / k)
    return(0.5 * if (ratio > 1) {
      ratio + log1p(-exp(-ratio))
    } else {
      log(expm1(ratio))
    })
  }
  root <- stats::uniroot(
    function(log_k) {
      return(log_cv(log_k) - log(cv))
    },
    interval = log(c(0.1, 50)), extendInt = "downX", tol = 1e-12
  )
  return(exp(root$root))
}

#' Tree structure of each pathway
#'
#' Checks every pathway's delays form a tree with one root and returns, per
#' pathway, the parent event and the delay into each event, the events in
#' topological order (root first) and the depth of the tree.
#' @param delays A `epidisttree_delays` object.
#' @return A list with `events`, `pathways` and integer matrices `active`,
#'   `parent`, `pdelay` and `order` (pathways by events), and `depth`.
#' @keywords internal
.edt_delay_structure <- function(delays) {
  events <- unique(c(delays$from, delays$to))
  pathways <- sort(unique(unlist(delays$pathway)))
  n_e <- length(events)
  n_g <- length(pathways)
  active <- parent <- pdelay <- topo <- matrix(0L, n_g, n_e)
  depth <- integer(n_g)
  for (g in seq_len(n_g)) {
    in_g <- vapply(
      delays$pathway, function(x) {
        return(pathways[g] %in% x)
      }, logical(1)
    )
    d <- delays[in_g, , drop = FALSE]
    from <- match(d$from, events)
    to <- match(d$to, events)
    if (anyDuplicated(to)) {
      cli_abort(c(
        "Delays in pathway {.val {pathways[g]}} do not form a tree.",
        x = "{.val {events[to[duplicated(to)]]}} has more than one parent."
      ))
    }
    nodes <- unique(c(from, to))
    root <- setdiff(nodes, to)
    if (length(root) != 1) {
      cli_abort(
        "Delays in pathway {.val {pathways[g]}} must have exactly one root."
      )
    }
    active[g, nodes] <- 1L
    parent[g, to] <- from
    pdelay[g, to] <- which(in_g)
    ord <- root
    level <- 0L
    frontier <- root
    while (length(frontier) > 0) {
      frontier <- to[from %in% frontier]
      if (length(frontier) > 0) level <- level + 1L
      ord <- c(ord, frontier)
    }
    if (length(ord) != length(nodes)) {
      cli_abort("Delays in pathway {.val {pathways[g]}} contain a cycle.")
    }
    topo[g, seq_along(ord)] <- as.integer(ord)
    depth[g] <- max(level, 1L)
  }
  return(list(
    events = events, pathways = pathways, active = active, parent = parent,
    pdelay = pdelay, order = topo, depth = depth
  ))
}

#' Maximum delay of each delay
#'
#' @param D One maximum delay for every delay, or one per delay.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return An integer vector with one maximum delay per delay.
#' @keywords internal
.edt_limits <- function(D, st) {
  return(rep_len(as.integer(D), max(st$pdelay)))
}

#' Sum of per-delay values from the root to each event of each pathway
#'
#' @param st The tree structure from [.edt_delay_structure()].
#' @param x One value for every delay, or one per delay.
#' @return A numeric matrix with a row per pathway and a column per event.
#'   An event the pathway lacks is `NA`.
#' @keywords internal
.edt_event_limit <- function(st, x) {
  x <- .edt_limits(x, st)
  since <- matrix(NA_real_, nrow(st$order), ncol(st$order))
  for (g in seq_len(nrow(st$order))) {
    ord <- st$order[g, st$order[g, ] > 0]
    since[g, ord[1]] <- 0
    for (e in ord[-1]) {
      since[g, e] <- since[g, st$parent[g, e]] + x[st$pdelay[g, e]]
    }
  }
  return(since)
}

#' Longest sum of per-delay values along a path of each pathway
#'
#' @inheritParams .edt_event_limit
#' @return An integer vector with one value per pathway.
#' @keywords internal
.edt_path_limit <- function(st, x) {
  since <- .edt_event_limit(st, x)
  return(vapply(seq_len(nrow(since)), function(g) {
    # A root-only pathway spans one delay, as `depth` counts it as one, so
    # its grid and window match those of `depth`.
    if (sum(st$order[g, ] > 0) == 1L) {
      return(max(.edt_limits(x, st)))
    }
    return(as.integer(max(since[g, ], na.rm = TRUE)))
  }, integer(1)))
}

#' First day a row's root can fall on
#'
#' A row with a recorded root can have it on that day. A row without one
#' has its root at or after each recorded event's date less the longest
#' path from the root to that event, so on or after the latest of these. A
#' row with several possible pathways takes the earliest over them.
#' @param date_mat Matrix of recorded dates, one column per event.
#' @param paths Possible pathways of each row, as a bit mask.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param max_delay The maximum delay of each delay.
#' @return A numeric vector with one day per row.
#' @keywords internal
.edt_root_first <- function(date_mat, paths, st, max_delay) {
  since <- .edt_event_limit(st, max_delay)
  first <- rep(Inf, nrow(date_mat))
  for (g in seq_len(nrow(since))) {
    possible <- bitwAnd(paths, 2L^(g - 1L)) > 0L
    at <- date_mat - rep(since[g, ], each = nrow(date_mat))
    at[, is.na(since[g, ])] <- NA
    root <- st$order[g, 1]
    latest <- suppressWarnings(apply(at, 1, max, na.rm = TRUE))
    latest[is.infinite(latest)] <- Inf
    found <- ifelse(is.na(date_mat[, root]), latest, date_mat[, root])
    first <- ifelse(possible, pmin(first, found), first)
  }
  return(first)
}

#' Reach of each pathway
#'
#' The latest an event can fall after the root: the longest sum along a
#' path of the maximum delays less one day.
#'
#' @inheritParams .edt_limits
#' @return An integer vector with one reach per pathway.
#' @keywords internal
.edt_reach <- function(st, D) {
  return(.edt_path_limit(st, .edt_limits(D, st) - 1L))
}
