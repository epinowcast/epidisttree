#' Simulate a multi-event line list with errors, missingness, censoring and
#' truncation
#'
#' Simulates true event dates on the delay trees of `delays`, then records
#' them as `chronofix` does. Each event has one continuous time and its date
#' is the day it falls on. The root is uniform within its day, or follows
#' [primarycensored::rexpgrowth()] at rate `pgrowth`. Each child is its
#' parent's time plus a continuous delay, so the delays into and out of a
#' middle event share its time within the day. The daily delay between two
#' events is truncated at `max_delay`. Each date that
#' has happened by `obs_date` is missing with probability `pmiss` and
#' otherwise wrong with probability `perror`. A wrong date is drawn from the
#' error family `error`, as in [epidisttree_family()], between `date_min`
#' and `obs_date`. As in the model, a uniform wrong date may be the true
#' date, and a kernel moves a date by up to the distance it extends.
#' Events after `obs_date` have not happened yet and are not recorded.
#' Individuals whose root event is after `obs_date`, or who have no recorded
#' date, are not in the line list. With an `entry` event, only individuals
#' whose entry event is on or before `obs_date` are in the line list.
#'
#' To recover the true values, give the fit the same `date_min` and `obs_date`
#' in [as_epidist_tree_model()], as wrong dates fall between them. Otherwise
#' the range is set from the recorded dates, and `perror` is a little too low.
#'
#' @section Simulating from a formula:
#' `formula` takes the formula of a fit and `values` the true value of each of
#' its parameters, by the names a fit gives them. A call without `values`
#' stops and lists every name with its meaning. Values are on the scale of the
#' linear predictor, so `b_pmiss_Intercept` is a log-odds. Group effects are
#' drawn from their standard deviations and correlations, unless `values`
#' gives them. Smooths and Gaussian processes are drawn in the same way.
#' Their coefficients depend on the data and the basis, so compare their
#' curves with a fit and not their coefficients.
#'
#' The other arguments, such as `mean` and `sd`, give the parameters that have
#' no formula.
#'
#' A parameter can depend on any column of `data` and, for `lroot`, on the
#' root date, as in the model. A delay cannot depend on a person's true root
#' date, as the model cannot either. Terms with [brms::me()] and
#' autocorrelation terms such as [brms::ar()] are not supported.
#'
#' @param n Number of individuals before truncation. Defaults to the rows of
#'   `data`.
#' @param delays A [epidisttree_delays()] object.
#' @param mean,sd Mean and standard deviation of each delay before
#'   truncation, for the families they fix: lognormal, gamma, Weibull and
#'   exponential. An exponential delay uses `mean` alone. Named values are
#'   matched to the delays by the `name` column of `delays`, and unnamed
#'   values follow the order of `delays`. A delay given in `dpars` is left
#'   out of named values and is `NA` in unnamed ones.
#' @param dpars Optional parameters of the delays, as a list named by delay
#'   with one named list of parameters per delay. The names are the
#'   family's distributional parameters in `epidist`, such as `mu`, `sigma`
#'   and `Q` for [epidist::gengamma()]. The values are before any link,
#'   each one finite number. A parameter with an identity link can be any
#'   number and one with another link, such as log, is above zero. A delay
#'   is given here or by `mean` and `sd`, not both. This simulates any
#'   family `epidist` supports.
#' @param family The family of every delay, as in [epidist::epidist()], or
#'   the output of [epidisttree_family()] to give some delays their own or to
#'   set the error family.
#' @param start,end First and last possible dates of the root event.
#' @param pgrowth Daily exponential growth rate of root events. It is also the
#'   growth rate of the root event within its day, as with
#'   `primary = "expgrowth"` in [as_epidist_tree_model()].
#' @param pathway_probs Probabilities of each pathway in `delays`. Named
#'   probabilities are matched to the pathways by name, and every pathway
#'   needs one. Unnamed probabilities follow the order of the pathways in
#'   `delays`. Defaults to equal probabilities.
#' @param pmiss,perror Probability a date is missing, and that a recorded
#'   date is wrong, as in the model. Each is one probability shared by every
#'   event, or one per event, named by event or in the event order of
#'   `delays`.
#' @param error The error family, or several for a mixture, as in
#'   [epidisttree_family()]. `NULL`, the default, uses the error family of
#'   `family`, which is uniform unless [epidisttree_family()] sets another. It
#'   stops if both are given and differ.
#' @param errorscale,errorsd Scale of the Laplace kernel and standard
#'   deviation of the normal kernel, in days.
#' @param errortheta Mixing weights of the error families, in the order of
#'   `error` and summing to one. Defaults to equal weights.
#' @param obs_date The date the line list is extracted. Defaults to the
#'   latest true date, so every event has happened. `Inf` is the same as
#'   `NULL`. It is one date for every individual.
#' @param date_min Earliest date an erroneous date can take. Defaults to
#'   `start`.
#' @param entry Optional name of the event that puts an individual in the
#'   line list, such as hospital admission. It must be in every pathway.
#'   `NULL` uses the root event.
#' @param max_delay Maximum length of each delay in days, one number or one
#'   per delay named by delay, as in [as_epidist_tree_model()]. Delays
#'   are truncated to `0` to `max_delay - 1` days. `Inf` leaves a delay
#'   untruncated, for every delay or for some.
#' @param data Optional data frame with one row per person, holding the
#'   covariates of `formula`. Its columns are kept in the line list. A
#'   `pathway` column sets each person's pathway, and is needed when a
#'   covariate depends on the pathway. An `id` column names the people.
#' @param formula Optional formula of the model, as in [epidist::epidist()].
#' @param values Named vector of the true values of the parameters in
#'   `formula`. Leave it out to get an error that lists the names to copy.
#' @return A list of data frames. `observed`, `true` and `error` have one row
#'   per individual in the line list, with columns `id`, `pathway` and one per
#'   event, and the covariates of `data`. The others hold the true values
#'   used, with the columns and labels of the matching draws, so they join to
#'   the draws:
#'
#'   * `true_delays` has one row per delay, with `delay`, `delay_pathways`,
#'     `mean` and `sd`, as in [epidisttree_delay_summary_draws()]. The mean
#'     and standard deviation are of the untruncated delay.
#'   * `true_probs` has one row per event, with `event`, `perror`, `pmiss` and
#'     the parameters of an error kernel or mixture, as in
#'     [epidisttree_prob_draws()].
#'   * `true_pathways` has one row per pathway, with `pathway` and `prob`, as
#'     in [epidisttree_pathway_draws()]. It is `NULL` when `data` gives the
#'     pathways.
#'   * `true_pars`, with a `formula`, has one row per parameter, with
#'     `variable` and `value`, including the group effects drawn.
#'
#'   With a `formula` they have a row for each combination of its covariates.
#'   [plot()][plot.epidisttree_delay_draws()] takes `true_delays` as its
#'   `true_values`, and [plot_epidisttree_probs()] takes `true_probs`.
#' @family simulate
#' @export
#' @examples
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   50, delays,
#'   mean = c(onsetreport = 3, onsethosp = 5),
#'   sd = c(onsetreport = 2, onsethosp = 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-02-20")
#' )
#' head(sim$observed)
#' sim$true_delays
#' sim$true_probs
#'
#' # A delay given by its parameters, here a generalised gamma
#' sim <- simulate_epidisttree(
#'   50, delays,
#'   mean = c(onsetreport = 3), sd = c(onsetreport = 2),
#'   dpars = list(onsethosp = list(mu = 1.5, sigma = 0.5, Q = 1.2)),
#'   family = epidisttree_family(onsethosp = epidist::gengamma()),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#'
#' # A delay and missing dates that differ by age, and districts that differ
#' people <- data.frame(
#'   age = rep(c("old", "young"), 25), district = rep(letters[1:5], each = 10)
#' )
#' sim <- simulate_epidisttree(
#'   data = people, delays = delays,
#'   formula = brms::bf(
#'     mu ~ 1, muonsethosp ~ age + (1 | district), pmiss ~ age
#'   ),
#'   values = c(
#'     b_muonsethosp_Intercept = 1.5, b_muonsethosp_ageyoung = -0.5,
#'     sd_district__muonsethosp_Intercept = 0.3,
#'     b_pmiss_Intercept = -2, b_pmiss_ageyoung = 1
#'   ),
#'   mean = c(onsetreport = 3), sd = c(onsetreport = 2),
#'   dpars = list(onsethosp = list(sigma = 0.5)),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' sim$true_pars
simulate_epidisttree <- function(n = nrow(data), delays, mean = NULL, sd = NULL,
                                 dpars = NULL, family = brms::lognormal(),
                                 start, end,
                                 pgrowth = 0, pathway_probs = NULL,
                                 pmiss = 0.2, perror = 0.05,
                                 error = NULL, errorscale = 3,
                                 errorsd = 3, errortheta = NULL,
                                 obs_date = NULL, date_min = start,
                                 entry = NULL, max_delay = 30,
                                 data = NULL, formula = NULL,
                                 values = NULL) {
  # The parameters the call itself gives, which a formula cannot also give.
  given <- c(
    pmiss = !missing(pmiss), perror = !missing(perror),
    errorscale = !missing(errorscale), errorsd = !missing(errorsd),
    pgrowth = !missing(pgrowth)
  )
  assert_data_frame(data, null.ok = TRUE)
  assert_count(n, positive = TRUE)
  assert_numeric(max_delay, lower = 1, any.missing = FALSE)
  assert_class(delays, "epidisttree_delays")
  assert_numeric(
    pmiss,
    lower = 0, upper = 1, any.missing = FALSE, min.len = 1
  )
  assert_numeric(
    perror,
    lower = 0, upper = 1, any.missing = FALSE, min.len = 1
  )
  error <- .edt_sim_error(error, family)
  kinds <- .edt_check_error(error)
  # A zero scale has no kernel, as under the log link of the model.
  assert_number(errorscale, lower = .Machine$double.eps)
  assert_number(errorsd, lower = .Machine$double.eps)
  if (is.null(errortheta)) {
    errortheta <- rep(1 / length(error), length(error))
  } else {
    given[.edt_error_dpars(kinds)$theta[-1]] <- TRUE
  }
  assert_numeric(
    errortheta,
    lower = 0, len = length(error), any.missing = FALSE
  )
  if (abs(sum(errortheta) - 1) > 1e-8) {
    cli_abort("{.arg errortheta} must sum to one.")
  }
  st <- .edt_delay_structure(delays)
  delays <- .edt_set_families(delays, .edt_delay_families(family, delays))
  if (!is.null(pathway_probs)) given[.edt_ppath_dpars(st$pathways)] <- TRUE
  people <- .edt_check_people(data, n, st)
  if (!is.null(people$g) && !is.null(pathway_probs)) {
    cli_abort("{.arg data} gives the pathways, so leave out
              {.arg pathway_probs}.")
  }
  moments <- .edt_check_delay_moments(
    delays, mean, sd, dpars,
    partial = !is.null(formula)
  )
  if (length(max_delay) == 1L && is.null(names(max_delay))) {
    max_delay <- stats::setNames(rep(max_delay, nrow(delays)), delays$name)
  }
  inf <- names(max_delay)[is.infinite(max_delay)]
  max_delay[inf] <- 1
  max_delay <- as.numeric(.edt_check_max_delay(max_delay, delays$name))
  max_delay[delays$name %in% inf] <- Inf
  simple <- list(
    dpars = .edt_moment_dpars(delays, moments), pmiss = pmiss,
    perror = perror,
    sizes = c(errorscale = errorscale, errorsd = errorsd),
    theta = errortheta, pgrowth = pgrowth,
    pathway_probs = .edt_pathway_probs(pathway_probs, st$pathways),
    given = names(given)[given]
  )
  start <- as.Date(start)
  end <- as.Date(end)
  if (start > end) {
    cli_abort("{.arg start} must be on or before {.arg end}.")
  }
  obs_time <- .edt_obs_days(obs_date %||% Inf)
  if (obs_time < as.numeric(start)) {
    cli_abort("{.arg obs_date} must be on or after {.arg start}.")
  }
  truth <- if (is.null(formula)) {
    if (!is.null(values)) cli_abort("{.arg values} needs {.arg formula}.")
    .edt_simple_truth(simple, delays, moments, st, kinds, n)
  } else {
    .edt_formula_truth(
      people$data, delays, formula, values, family, error, simple,
      start, end, max_delay
    )
  }
  if (!is.null(people$g)) truth$true["true_pathways"] <- list(NULL)
  days <- as.integer(start):as.integer(end)
  growth <- truth$pgrowth %||% pgrowth
  root_day <- days[if (is.null(truth$lroot)) {
    sample.int(
      length(days), n,
      replace = TRUE, prob = exp(pgrowth * (days - days[1]))
    )
  } else {
    .edt_rcat(truth$lroot)
  }]
  g <- people$g %||% if (is.null(truth$lpp)) {
    sample.int(
      length(st$pathways), n,
      replace = TRUE, prob = simple$pathway_probs
    )
  } else {
    .edt_rcat(truth$lpp)
  }
  n_e <- length(st$events)
  true_day <- matrix(NA_real_, n, n_e, dimnames = list(NULL, st$events))
  # Each event has one continuous time, from which its date is the day it
  # falls on. A child is its parent's time plus a continuous delay, so the
  # delays into and out of a middle event share its time within the day.
  cont <- true_day
  for (gi in seq_along(st$pathways)) {
    rows <- which(g == gi)
    if (length(rows) == 0) next
    ord <- .edt_pathway_events(st, gi)
    cont[rows, ord[1]] <- root_day[rows] +
      .edt_rwithin(length(rows), .edt_take(growth, rows))
    for (e in ord[-1]) {
      k <- st$pdelay[gi, e]
      cont[rows, e] <- .edt_rchild(
        cont[rows, st$parent[gi, e]], delays$dist[k],
        max_delay = max_delay[[k]],
        dpars = lapply(truth$dpars[[k]], .edt_take, rows = rows)
      )
    }
  }
  true_day[] <- floor(cont)
  # The observation time is numeric, as days since the epoch.
  obs_time <- if (is.infinite(obs_time)) {
    max(true_day, na.rm = TRUE)
  } else {
    as.integer(obs_time)
  }
  date_min <- as.integer(as.Date(date_min))
  happened <- !is.na(true_day) & true_day <= obs_time
  recorded <- happened & !.edt_rbern(truth$pmiss)
  error <- recorded & .edt_rbern(truth$perror)
  observed <- ifelse(recorded, true_day, NA_real_)
  # A uniform wrong date can fall on the true day, as in the likelihood.
  wrong <- which(error)
  n_wrong <- length(wrong)
  who <- row(error)[wrong]
  observed[wrong] <- .edt_draw_wrong(
    date_min - 1 +
      sample.int(obs_time - date_min + 1, n_wrong, replace = TRUE),
    true_day[wrong], date_min, obs_time, kinds,
    truth$theta[who, , drop = FALSE], lapply(truth$sizes, `[`, who),
    min(.edt_error_reach(kinds), obs_time - date_min)
  )
  error[!recorded] <- NA
  entry <- .edt_check_entry(entry, st)
  entry_day <- if (is.null(entry)) root_day else true_day[, entry]
  keep <- entry_day <= obs_time & rowSums(recorded) > 0
  to_df <- function(m, as_date = TRUE) {
    out <- data.frame(
      id = people$id[keep] %||% seq_len(sum(keep)),
      pathway = st$pathways[g[keep]],
      stringsAsFactors = FALSE
    )
    for (e in st$events) {
      out[[e]] <- if (as_date) {
        as.Date(m[keep, e])
      } else {
        m[keep, e]
      }
    }
    if (length(people$covariates) > 0) {
      out[people$covariates] <- people$data[keep, people$covariates]
    }
    return(out)
  }
  return(c(list(
    observed = to_df(observed),
    true = to_df(true_day),
    error = to_df(error, as_date = FALSE)
  ), truth$true))
}

#' The error family to simulate from
#' @param error,family As in [simulate_epidisttree()].
#' @return The error family, that of `family` when `error` is `NULL`.
#' @keywords internal
.edt_sim_error <- function(error, family) {
  in_family <- if (is.list(family)) family$error
  if (is.null(error)) {
    return(in_family %||% "uniform")
  }
  if (!is.null(in_family) && !identical(error, in_family)) {
    cli_abort(c(
      "{.arg error} and the error family of {.arg family} must be the same.",
      x = "{.arg error} is {.val {error}} and {.arg family} has
      {.val {in_family}}.",
      i = "Give the error family in one of them. The order of a mixture
      counts, as {.arg errortheta} follows it."
    ))
  }
  return(error)
}

#' Check the people to simulate
#' @param data `NULL`, or a data frame with one row per person.
#' @param n Number of people.
#' @param st The delay structure.
#' @return A list with `data`, `g`, the index of each person's pathway when
#'   `data` gives it, `id`, when `data` has one, and `covariates`, the names
#'   of its other columns.
#' @keywords internal
.edt_check_people <- function(data, n, st) {
  if (is.null(data)) {
    return(list(data = data.frame(row.names = seq_len(n))))
  }
  if (n != nrow(data)) {
    cli_abort("{.arg n} must be the number of rows of {.arg data}.")
  }
  data <- as.data.frame(data)
  # The model makes columns with these names.
  assert_names(
    names(data),
    disjunct.from = c(st$events, "root_day"), .var.name = "names(data)"
  )
  if (!is.null(data[["pathway"]])) {
    data$pathway <- as.character(data$pathway)
    if (anyNA(data$pathway)) {
      cli_abort(c(
        "Every person needs a pathway in {.arg data}.",
        i = "Set some to {.val {NA}} in {.field observed} afterwards for
        pathways that are not known."
      ))
    }
    assert_subset(data$pathway, st$pathways, .var.name = "data$pathway")
  }
  return(list(
    data = data, id = data[["id"]],
    g = if (!is.null(data[["pathway"]])) match(data$pathway, st$pathways),
    covariates = setdiff(names(data), c("id", "pathway"))
  ))
}

#' The parameters each delay's moments fix
#' @param delays An `epidisttree_delays` object with families.
#' @param moments Output of [.edt_check_delay_moments()].
#' @return A list with the named parameters of each delay, those given or
#'   those its mean and standard deviation fix.
#' @keywords internal
.edt_moment_dpars <- function(delays, moments) {
  return(lapply(seq_len(nrow(delays)), function(k) {
    if (!is.null(moments$dpars[[k]]) || is.na(moments$mean[k])) {
      return(moments$dpars[[k]])
    }
    return(.edt_sim_dpars(delays$dist[k], moments$mean[k], moments$sd[k]))
  }))
}

#' True values without a formula, for each person
#' @param simple The values of the arguments, as built by
#'   [simulate_epidisttree()].
#' @param delays An `epidisttree_delays` object with families.
#' @param moments Output of [.edt_check_delay_moments()].
#' @param st The delay structure.
#' @param kinds The error families.
#' @param n Number of people.
#' @return As [.edt_formula_truth()], with one value where people share it.
#' @keywords internal
.edt_simple_truth <- function(simple, delays, moments, st, kinds, n) {
  events <- st$events
  pmiss <- .edt_per_event(simple$pmiss, events, "pmiss")
  perror <- .edt_per_event(simple$perror, events, "perror")
  each <- function(x) {
    return(matrix(x, n, length(x), byrow = TRUE))
  }
  probs <- simple$pathway_probs
  return(list(
    dpars = simple$dpars, pmiss = each(pmiss), perror = each(perror),
    theta = each(simple$theta), sizes = lapply(simple$sizes, rep, n),
    true = list(
      true_delays = .edt_true_delays(
        delays, moments$mean, moments$sd, moments$dpars
      ),
      true_probs = .edt_true_probs(
        events, perror, pmiss, kinds, simple$sizes[["errorscale"]],
        simple$sizes[["errorsd"]], simple$theta
      ),
      true_pathways = data.frame(
        pathway = st$pathways, prob = probs / sum(probs),
        stringsAsFactors = FALSE
      )
    )
  ))
}

#' Take the values of some people
#' @param x One value shared by everyone, or one for each person.
#' @param rows The people.
#' @return `x` when shared, and otherwise its values for `rows`.
#' @keywords internal
.edt_take <- function(x, rows) {
  return(if (length(x) == 1L) x else x[rows])
}

#' Draw a category for each person
#' @param lp A matrix of log weights, with a row for each person.
#' @return The column drawn for each row.
#' @keywords internal
.edt_rcat <- function(lp) {
  # The largest of the log weights plus Gumbel noise.
  return(max.col(lp - log(stats::rexp(length(lp))), ties.method = "first"))
}

#' True mean and standard deviation of each simulated delay
#'
#' A delay given by its parameters takes the moments they imply, from
#' [epidist::add_summaries()]. An exponential delay's standard deviation is
#' its mean.
#' @param delays An `epidisttree_delays` object with families.
#' @param mean,sd,dpars Output of [.edt_check_delay_moments()].
#' @return A data frame with one row per delay and columns `delay`,
#'   `delay_pathways`, `mean` and `sd`.
#' @keywords internal
.edt_true_delays <- function(delays, mean, sd, dpars) {
  sd <- ifelse(delays$dist == "exponential", mean, sd)
  for (k in which(!vapply(dpars, is.null, logical(1)))) {
    implied <- .edt_add_summaries(
      as.data.frame(dpars[[k]]), delays$family[[k]]
    )
    mean[k] <- implied$mean
    sd[k] <- implied$sd
  }
  return(data.frame(
    .edt_delay_labels(delays),
    mean = as.numeric(mean), sd = as.numeric(sd), stringsAsFactors = FALSE
  ))
}

#' True error and missingness probabilities of each simulated event
#' @param events Event names.
#' @param perror,pmiss One probability per event.
#' @param kinds Error families.
#' @param errorscale,errorsd Kernel scales, kept for the kernels in `kinds`.
#' @param errortheta One weight per error family, kept for a mixture.
#' @return A data frame with one row per event and the columns of
#'   [epidisttree_prob_draws()] from `event` on.
#' @keywords internal
.edt_true_probs <- function(events, perror, pmiss, kinds, errorscale,
                            errorsd, errortheta) {
  out <- data.frame(
    event = events, perror = perror, pmiss = pmiss,
    stringsAsFactors = FALSE, row.names = NULL
  )
  if ("laplace" %in% kinds) out$errorscale <- errorscale
  if ("normal" %in% kinds) out$errorsd <- errorsd
  if (length(kinds) > 1L) {
    out[paste0("errortheta", kinds)] <- as.list(unname(errortheta))
  }
  return(out)
}

#' Draw which cells of a matrix of probabilities happen
#' @param p A matrix of probabilities.
#' @return A logical matrix of the same shape.
#' @keywords internal
.edt_rbern <- function(p) {
  return(matrix(stats::runif(length(p)) < p, nrow(p), ncol(p)))
}

#' Expand a per-event simulation setting
#' @param x A single value, or one per event (named, or in event order).
#' @param events Event names.
#' @param arg Argument name, for errors.
#' @return A vector with one value per event, in event order.
#' @keywords internal
.edt_per_event <- function(x, events, arg) {
  if (length(x) == 1) {
    return(rep(x, length(events)))
  }
  if (!is.null(names(x))) {
    assert_set_equal(names(x), events, .var.name = arg)
    return(unname(x[events]))
  }
  assert_numeric(x, len = length(events), .var.name = arg)
  return(x)
}

#' Draw a root's time within its day
#'
#' The time is uniform within the day, or follows
#' [primarycensored::rexpgrowth()] when `pgrowth` is not zero.
#' @param n Number of draws.
#' @param pgrowth Exponential growth rate of the root event within its day,
#'   one or one for each draw.
#' @return Times from 0 to 1.
#' @keywords internal
.edt_rwithin <- function(n, pgrowth = 0) {
  if (length(pgrowth) > 1L) {
    return(vapply(pgrowth, .edt_rwithin, numeric(1), n = 1L))
  }
  primary <- .edt_primary(if (pgrowth != 0) pgrowth)
  return(do.call(
    primary$rdist, c(list(n = n, min = 0, max = 1), primary$values)
  ))
}

#' Draw the continuous times of a child event
#'
#' Each child time is its parent's time plus a continuous delay. The
#' daily delay between their dates is truncated to `0` to `max_delay - 1`
#' days, as in the model, by drawing again any that fall outside.
#'
#' @param parent Continuous times of the parent, in days.
#' @param family Delay family.
#' @param mean,sd Mean and standard deviation, used when `dpars` is `NULL`.
#' @param max_delay Daily delays are truncated to `0` to `max_delay - 1`.
#' @param dpars `NULL`, or a named list of the family's parameters in the
#'   names of [epidist::epidist_family_dist()], which replaces `mean` and
#'   `sd`. Each has one value or one for each parent.
#' @return The continuous times of the child, in days.
#' @keywords internal
.edt_rchild <- function(parent, family, mean = NA, sd = NA, max_delay = Inf,
                        dpars = NULL) {
  sim_dist <- .edt_sim_dist(family, mean, sd, dpars)
  draw <- function(at) {
    dist_args <- lapply(sim_dist$args, .edt_take, rows = at)
    return(do.call(sim_dist$rdist, c(list(length(at)), dist_args)))
  }
  child <- parent + draw(seq_along(parent))
  late <- which(floor(child) - floor(parent) >= max_delay)
  tries <- 0L
  while (length(late) > 0) {
    tries <- tries + 1L
    if (tries > 1000L) {
      cli_abort(c(
        "A {.val {family}} delay is almost always longer than its
        {.arg max_delay} of {max_delay} days for {length(late)}
        {?person/people}.",
        i = "Raise {.arg max_delay} or give the delay a shorter mean."
      ))
    }
    child[late] <- parent[late] + draw(late)
    late <- late[floor(child[late]) - floor(parent[late]) >= max_delay]
  }
  return(child)
}

#' A delay's random generator and native parameters
#'
#' The parameters are `dpars` when given, and otherwise follow from `mean`
#' and `sd`. Only the families whose parameters the mean and standard
#' deviation fix, see [.edt_from_moments()], can be given by moments.
#'
#' @param family Delay family.
#' @param mean,sd Mean and standard deviation.
#' @param dpars `NULL`, or a named list of the family's parameters, with
#'   the names in `epidist::epidist_family_dist(family)$dpars`.
#' @return A list with `rdist`, a random generator, and `args`, its
#'   parameters.
#' @keywords internal
.edt_sim_dist <- function(family, mean, sd, dpars = NULL) {
  delay_dist <- epidist::epidist_family_dist(family)
  dpars <- dpars %||% .edt_sim_dpars(family, mean, sd)
  assert_set_equal(names(dpars), delay_dist$dpars, .var.name = "dpars")
  return(list(rdist = delay_dist$r, args = delay_dist$args(dpars)))
}

#' The parameters a mean and standard deviation fix
#' @inheritParams .edt_sim_dist
#' @return A named list. It aborts for a family they do not fix.
#' @keywords internal
.edt_sim_dpars <- function(family, mean, sd) {
  dpars <- .edt_from_moments(family, mean, sd)
  if (is.null(dpars)) {
    cli_abort(c(
      "A {.val {family}} delay needs {.arg dpars}.",
      i = "Its mean and standard deviation do not fix its parameters.",
      "*" = "{.arg dpars} takes
      {.val {epidist::epidist_family_dist(family)$dpars}}."
    ))
  }
  return(dpars)
}

#' Check the values of one delay's parameters
#'
#' Each value is one finite number. A parameter with the identity link can
#' be any number. A parameter with any other link, such as log or softplus,
#' is above zero, since the link exists to keep it there.
#' @param d Named list of parameter values.
#' @param family The delay's `brms` or `epidist` family.
#' @param delay Delay name, for errors.
#' @return `d`, invisibly.
#' @keywords internal
.edt_check_dpar_values <- function(d, family, delay) {
  for (nm in names(d)) {
    link <- if (nm == "mu") family$link else family[[paste0("link_", nm)]]
    assert_number(
      d[[nm]],
      finite = TRUE,
      lower = if (identical(link, "identity")) -Inf else .Machine$double.xmin,
      .var.name = sprintf("dpars$%s$%s", delay, nm)
    )
  }
  return(invisible(d))
}

#' Check the parameters and moments of each simulated delay
#'
#' Each delay takes its parameters from `dpars` when it is named there.
#' Otherwise it takes its mean and standard deviation. Giving a delay both
#' ways is an error.
#' @param delays An `epidisttree_delays` object with families.
#' @param mean,sd `NULL` or numeric vectors, named by delay or with one value
#'   per delay in order. A delay named in `dpars` is left out or `NA`.
#' @param dpars `NULL`, or a list named by delay of named lists of family
#'   parameters.
#' @param partial Whether a delay can lack parameters, as a formula can give
#'   them.
#' @return `dpars` as a list with one element per delay, `NULL` where the
#'   delay is given by moments, and `mean` and `sd` with one value per
#'   delay.
#' @keywords internal
.edt_check_delay_moments <- function(delays, mean, sd, dpars,
                                     partial = FALSE) {
  n_d <- nrow(delays)
  if (!is.null(dpars)) {
    assert_list(dpars, names = "unique", types = "list")
    assert_subset(names(dpars), delays$name, .var.name = "dpars")
  }
  given <- delays$name %in% names(dpars)
  mean <- .edt_per_delay(mean, delays$name, "mean")
  sd <- .edt_per_delay(sd, delays$name, "sd")
  both <- given & !(is.na(mean) & is.na(sd))
  if (any(both)) {
    cli_abort(c(
      "A delay takes {.arg mean} and {.arg sd} or {.arg dpars}, not both.",
      x = "Both are given for {.val {delays$name[both]}}."
    ))
  }
  lacking <- !given & (is.na(mean) | is.na(sd))
  # With a formula a delay can lack both.
  if (partial) lacking <- lacking & !(is.na(mean) & is.na(sd))
  if (any(lacking)) {
    cli_abort(c(
      "{.arg mean} and {.arg sd} or {.arg dpars} must give every delay.",
      x = "Missing for {.val {delays$name[lacking]}}."
    ))
  }
  per_delay <- lapply(seq_len(n_d), function(k) {
    if (!given[k]) {
      return(NULL)
    }
    fam <- epidist::epidist_family_dist(delays$dist[k])
    d <- dpars[[delays$name[k]]]
    assert_list(d, names = "unique", .var.name = "dpars")
    if (partial) {
      assert_subset(names(d), fam$dpars, .var.name = "dpars")
    } else {
      assert_set_equal(names(d), fam$dpars, .var.name = "dpars")
    }
    .edt_check_dpar_values(d, delays$family[[k]], delays$name[k])
    return(d)
  })
  return(list(dpars = per_delay, mean = mean, sd = sd))
}

#' Put a delay moment in the order of the delays
#' @param x `NULL`, or a numeric vector named by delay or with one value per
#'   delay in order.
#' @param delays Delay names.
#' @param arg Argument name, for errors.
#' @return An unnamed numeric vector with one value per delay, `NA` where `x`
#'   does not give one.
#' @keywords internal
.edt_per_delay <- function(x, delays, arg) {
  if (is.null(x)) {
    return(rep(NA_real_, length(delays)))
  }
  if (is.null(names(x))) {
    assert_numeric(x, lower = 0, len = length(delays), .var.name = arg)
    return(x)
  }
  assert_numeric(x, lower = 0, .var.name = arg)
  assert_names(
    names(x),
    type = "unique", subset.of = delays, .var.name = arg
  )
  return(unname(x[delays]))
}

#' Pathway probabilities in the order of the pathways
#' @param pathway_probs `NULL`, or a numeric vector of probabilities, named
#'   by pathway or in the order of `pathways`.
#' @param pathways Pathway names, in the model's order.
#' @return A numeric vector with one probability per pathway, in the order
#'   of `pathways`.
#' @keywords internal
.edt_pathway_probs <- function(pathway_probs, pathways) {
  if (is.null(pathway_probs)) {
    return(rep(1, length(pathways)))
  }
  assert_numeric(pathway_probs, lower = 0, any.missing = FALSE)
  if (!is.null(names(pathway_probs))) {
    assert_names(
      names(pathway_probs),
      type = "unique", permutation.of = pathways
    )
    pathway_probs <- pathway_probs[pathways]
  }
  assert_numeric(pathway_probs, len = length(pathways))
  if (sum(pathway_probs) <= 0) {
    cli_abort("{.arg pathway_probs} must have a positive sum.")
  }
  return(unname(pathway_probs))
}
