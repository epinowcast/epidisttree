# A missing date is stored as this in the `edt_d*` columns, so they stay
# integer and can be passed to Stan.
.edt_missing_date <- -100000L

#' Prepare a multi-event line list for the `epidisttree` model
#'
#' Converts a line list with one row per individual and one date column per
#' event into an `epidist_tree_model` object for [epidist::epidist()].
#'
#' Individuals with no recorded date are dropped, as they cannot appear in a
#' line list.
#'
#' Every row has an observation time, as in
#' [epidist::as_epidist_marginal_model()].
#' By default it is the latest recorded date.
#' - An unrecorded event is missing, with probability `pmiss`, or has not
#'   happened by the observation time.
#' - Recorded dates must be on or before the observation time.
#' - This corrects the right censoring of every delay.
#' - Each likelihood is conditioned on at least one recorded date.
#' - With `entry`, each likelihood is also conditioned on the entry event
#'   having happened by the observation time, which corrects right
#'   truncation. Use it for a line list defined by a later event, such as
#'   hospital admission.
#' - Use `obs_date = Inf` to fit without right censoring or truncation.
#'
#' Each delay has its own maximum. By default it is `obs_time_threshold`
#' times the 95th percentile of the delay between recorded dates, plus one
#' day. [epidist::as_epidist_marginal_model()] treats observation times
#' beyond `obs_time_threshold` times the longest delay as having no
#' truncation. The 95th percentile is used in place of the longest delay so
#' that a few wrong dates
#' do not set it. Wrong dates can still be common enough to reach that
#' percentile. A wrong date falls anywhere in the window, so it makes a
#' delay negative about as often as it makes it long, while a true delay is
#' never negative. So each negative recorded delay is taken to stand for one
#' long delay from a wrong date. The percentile is then taken without as
#' many of the longest recorded delays as there are negative ones, unless
#' negative delays are at least as many as the others. A line list with no
#' negative delays keeps all of its long delays, as these are then more
#' likely to be true. A delay with no recorded pair of dates takes
#' the largest
#' maximum of the others.
#'
#' With a finite `obs_date`, delays still to be recorded are cut short. So
#' the 95th percentile is a Kaplan-Meier estimate from the same recorded
#' delays, less the longest as above. Each row still waiting for the later
#' date of a delay is censored at the days it has been followed. It is
#' followed to `obs_date`, or to its last contact date if that is earlier.
#' A row is waiting only if every pathway it may take reaches the event and
#' no event after it is recorded. A row waiting longer than the delay's
#' maximum is taken to have a missing date, and the maximum depends on the
#' percentile, so the two are iterated until they settle. A date missing
#' for good on a row followed less than the maximum is also read as still
#' to come, so the estimate errs high. If fewer than 20 delays are
#' recorded, or the estimate does not reach the 95th percentile, the
#' percentile comes from the recorded delays alone, with a warning naming
#' the delay. The *root event* is the first event of every pathway, such as
#' onset. With an `entry` event after it, the line list holds only those whose
#' entry event has happened, so the delays up to it are cut short with no row
#' waiting for them. The estimate does not allow for that, and a warning is
#' given.
#'
#' Delays longer than their maximum less one
#' day are treated as wrong dates. So set `max_delay` for any delay you
#' expect to be longer than the line list shows. A value for each delay lets
#' you raise one delay without slowing the others.
#'
#' A row is treated as not censored, as
#' [epidist::as_epidist_marginal_model()] treats a row as not truncated,
#' when its observation time is at least its pathway's longest possible
#' delay after its latest recorded date. That delay is the longest sum along
#' a path of each delay's `max_delay` less one day. A message reports how
#' many rows this applies to. Unlike `epidist`, `obs_time_threshold` scales each
#' delay's 95th percentile rather than the longest delay, and each delay is
#' also capped at its `max_delay` because the likelihood sums over days up
#' to it. So treating these rows as not censored does not change the
#' likelihood.
#'
#' Every event shares one error probability, `perror`, and one missingness
#' probability, `pmiss`. Each event adds an offset to each on the logit
#' scale, named `perror` or `pmiss` followed by the lower case letters of the
#' event name (for example `pmissonset` and `perrordeath`). The probability
#' for an event is `inv_logit(pmiss + pmiss<event>)`. The `perror` and
#' `pmiss` formulas apply to every event. An offset's formula adds terms for
#' its event alone. For example, `brms::bf(mu ~ 1, pmiss ~ site,
#' pmisshosp ~ age)` gives the missingness of every event a site effect and
#' adds an age effect for hospitalisation alone. That age effect needs a
#' prior from you (see the default priors below). Every offset is fixed at
#' `0` unless the `formula` of [epidist::epidist()] names it. Events are
#' often missing at different rates. With a shared `pmiss` the extra
#' unrecorded dates of the most often missing event then count as not yet
#' happened, which lengthens the delays into it. Free that event's offset
#' when this is likely.
#' A pathway with a single event cannot inform `pmiss`, so its prior alone
#' sets it there.
#'
#' A row whose pathway is not known, such as a case whose outcome is not yet
#' recorded, has several possible pathways. Its likelihood mixes over them,
#' each weighted by its probability. The pathway probabilities sum to
#' one. Each later pathway has a parameter for its log-odds against the first,
#' `ppath` followed by the lower case letters of its name, with a
#' `brms` formula, intercept-only by default. They are in the model when some
#' row has several possible pathways, or when the formula names one, and
#' [epidisttree_pathway_draws()] returns them. A covariate derived from the
#' pathway, such as the outcome, is constant within each pathway among the
#' rows whose pathway is known, and may enter any term of any parameter. Each
#' individual then has a row for each pathway in the fit. If no row gives the
#' value for a pathway, it is taken from the pathway's name when every known
#' value is the same word of its own pathway's name, such as the last. So with
#' `dead` known for `hospital-dead` and `alive` for `hospital-alive`,
#' `community-alive` takes `alive`, and a message says so.
#'
#' With `threads`, the rows of an individual stay together, so the grainsize
#' is rounded up to whole individuals.
#'
#' With open pathways, the missingness of an event that only some pathways
#' have is confounded with the pathway probabilities. A row with neither
#' outcome recorded could be a death with its date missing, or a recovery
#' with its date missing. So the pathway probabilities and an offset for
#' each outcome cannot all be estimated: free at most one outcome's offset,
#' such as `pmissdeath ~ 1`, and let the other share `pmiss` with the events
#' every pathway has. Where both outcomes may be missing at their own
#' rates, give one offset an informative prior, or add a column that flags
#' how the outcome was followed up and use it in the `pmiss` formula.
#' In real time, the case fatality ratio of a group can rest on the prior for
#' its missing outcomes when one of its pathways has no outcome event, such as
#' recovery outside hospital. Recording who has died and who has survived by
#' the observation time, even without dates, separates them. Give each of
#' these people only the matching pathways in the `pathway` column.
#'
#' When every row has `obs_date = Inf`, an unrecorded event can only be
#' missing. The `pmiss` terms then do not depend on the true dates, so
#' `pmiss` cannot move the delays, `perror` or the imputed dates. It is then
#' fixed and leaves the model, unless the formula names it or one of its
#' offsets, for example `brms::bf(mu ~ 1, pmiss ~ 1)` or
#' `brms::bf(mu ~ 1, pmisshosp ~ 1)`. When pathways differ in length, the
#' pathway probabilities still need it, as each pathway leaves its own
#' number of events unrecorded, so it is estimated whenever they are in the
#' model.
#'
#' The root event falls in the *root window*, from `date_min` to the latest
#' finite observation time, or to the latest recorded date if that is later.
#' For a row with `obs_date = Inf` the root window ends at the latest first
#' recorded date of such rows that another date of the same row supports.
#' When no row has one, it ends at the latest first recorded date. A date
#' supports another when both can be right with every delay below its
#' `max_delay`. Wrong dates can still fall up to the latest recorded date.
#' A row whose only recorded date is after the end of the root window can
#' have its date read as wrong when it is right.
#'
#' By default (`primary = "curve"`) the root's date follows a curve over the
#' root window. The log of the curve is the distributional parameter
#' `lroot`, a smooth in `root_day`, the day of the window counted from zero.
#' Its default formula is `lroot ~ s(root_day, k = 8, fx = TRUE)`, a thin
#' plate spline with eight basis functions. A root window of four to seven
#' days has one for each day, such as `k = 5` for five days. `fx = TRUE` means
#' that the curve's bends are not penalised, so there is no standard deviation
#' to estimate. Its terms, one fewer than `k`, share a prior on growth (see
#' the priors below).
#'
#' A long outbreak with several waves may need a larger `k`, for example
#' `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 15, fx = TRUE))`. The prior on
#' growth stays the same, so each term has a tighter one.
#'
#' The dates of the most recent people are less certain. In a steady decline
#' with long delays, people first recorded in the last weeks with no root
#' date can have it filled in several days too early on average.
#'
#' The whole formula can be replaced through the `formula` of
#' [epidist::epidist()]. Without `fx = TRUE` a smooth has a standard
#' deviation (`sds`) that sets how much it bends, which is estimated and can
#' be slow to sample. The `lroot` formula takes any term `brms` allows for a
#' distributional parameter, such as `t2()`, `gp(root_day, k = 10)`,
#' `poly(root_day, 2)` or a linear trend.
#' It can also be non-linear, for example
#' `brms::bf(mu ~ 1, brms::nlf(lroot ~ a * root_day), a ~ 1)`. Set a prior on
#' each of its parameters, such as
#' `brms::prior(normal(0, 0.15), nlpar = "a")`, as they have no default. It
#' can also read covariates, for example
#' `s(root_day, k = 8, fx = TRUE, by = site)` or
#' `root_day + (root_day | site)`, which give one curve per value of `site`.
#' The formula must use `root_day`, as the curve would otherwise be flat. For
#' a flat curve, use `primary = "uniform"`. A window of one to three days is
#' too short for a curve, so the prior is then flat, as with
#' `primary = "uniform"`. Each curve is normalised over the window, so only
#' its shape is estimated. A fixed curve,
#' for example from `epinowcast` or `EpiNow2`, can be given instead with
#' `root_curve`. A curve adds one row per day of the window for each of its
#' values, with no individuals, to the data `brms` sees. They add nothing to
#' the likelihood, and `loo()` and `pp_check()` leave them out.
#'
#' To compare fits, [loo::loo()] works for every model, with one value for
#' each person (see [epidisttree-loo]). [loo::kfold()] and
#' [brms::reloo()] refit the model without some people, and also work for
#' every model (see [epidisttree-kfold]).
#'
#' `epidisttree` computes the curve in Stan from the code `brms` writes for
#' the `lroot` formula, as `brms` has no interface for a distributional
#' parameter's predictor on chosen rows. A formula whose
#' code it does not recognise stops with an error that names the `brms`
#' version and the formula.
#'
#' @section Default priors:
#' The priors are on the link scale, and for the intercept unless stated.
#'
#' | Parameter | Prior | When |
#' |---|---|---|
#' | Delay parameters | those of the `epidist` family | always |
#' | Delay location, if `epidist` has none | `normal(1.5, 1)` | always |
#' | Other delay parameters, if `epidist` has none | `normal(0, 1)` | always |
#' | `perror` | `normal(-3, 1)` | always |
#' | `pmiss` | `normal(-2, 1.5)` | a row is censored, or in the formula |
#' | `perror<event>`, `pmiss<event>` | `normal(0, 1)` | in the formula |
#' | `errorscale`, `errorsd` | `normal(log(3), 0.5)` | with that kernel |
#' | `errortheta<family>` | `logistic(0, 1)` | with an error mixture |
#' | `ppath<pathway>` | `logistic(0, 1)` | with pathway probabilities |
#' | `pgrowth` | `normal(0, 0.25)` | `primary = "expgrowth"` |
#' | `sds` of a root curve smooth | `normal(0, 1)` | without `fx = TRUE` |
#'
#' The prior of an offset shrinks the event towards the shared value. With two
#' pathways the prior of `ppath<pathway>` is uniform on the probability of the
#' second. The terms of the root curve have these priors.
#' - The growth per day of the root curve: `normal(0, 0.15)` on the day where
#'   the curve can be steepest, and tighter on the others. Growth of 0.15 a
#'   day doubles incidence every 4.6 days, and growth of 0.3, two standard
#'   deviations, every 2.3 days. For growth `r` the doubling time is
#'   `log(2) / r`. The prior is for the curve as a whole, whatever its basis
#'   or `k`. It is shared by `root_day`, `poly()`, the slope of a smooth and
#'   every term of a smooth with `fx = TRUE`. With more terms each has a
#'   tighter prior. With a curve per group from `by` it is for each curve.
#'   The prior on growth is the same forwards and backwards in time, unless
#'   the terms cannot make their own curves in reverse, as with
#'   `log(root_day + 1)`.
#'   Terms that add up, as in `site * root_day`, share it, so it is for the
#'   curve with most terms and the others have less.
#'   It does not count the bends of a smooth without `fx = TRUE`, `gp()`
#'   terms or group effects, which have priors of their own and add growth.
#'   Terms of a non-linear `lroot` formula, `mo()` terms and those with
#'   `decomp = "QR"` have no default.
#' - A term that only moves the level of a root curve, such as `site` in
#'   `lroot ~ site * root_day`: fixed at zero, as is the curve's intercept.
#'   Each curve is normalised, so its level has no effect on the
#'   likelihood.
#'
#' A prior you set for a term of the root curve replaces its default. One for
#' `class = "b"` of `lroot` that names no term does not reach those with a
#' default, and a message names them. A special prior such as `horseshoe()`
#' needs those defaults removed, and the error says how.
#'
#' If the outbreak could grow faster or slower than the default allows, set
#' your own prior on each term of the curve. The coefficient of a smooth or of
#' `poly()` is not growth per day, so its default prior reads its numbers from
#' the Stan data, under names that [epidist::epidist_prior()] shows. The
#' coefficients can be correlated, so the mean of a prior can depend on the
#' coefficients before it. Doubling the standard deviation for every term
#' doubles the prior on growth. For the first of the seven terms of the default
#' curve that is `brms::set_prior("normal(0, 2 * edt_growth_sd_sroot_day_1)",
#' class = "b", coef = "sroot_day_1", dpar = "lroot")`. For `sroot_day_2` to
#' `sroot_day_7`, keep each mean shown and double the standard deviation in the
#' same way. A prior you set for one term leaves those of the others as they
#' are. With `sample_prior = "yes"`, `brms` gives no prior draws for a term
#' whose prior mean depends on others. Use `sample_prior = "only"` for those.
#' For `primary = "expgrowth"` use
#' `brms::prior(normal(0, 0.5), class = "Intercept", dpar = "pgrowth")`.
#'
#' As in `brms`, the effect of a covariate has a flat prior unless you set
#' one. This holds for every parameter, and for each level in a formula with
#' no intercept, such as `pmissoutcome ~ 0 + place`. Always set a prior on the
#' effects of a covariate on an offset, for example
#' `brms::prior(normal(0, 1), class = "b", dpar = "pmissoutcome")`. Without
#' one the posterior can be improper when a level has few data.
#' In real time this happens when every unrecorded outcome of a level could
#' be still to come or belong to a pathway with no outcome. The estimates for
#' that level then rest on the prior you set.
#' [epidist::epidist()] names the effects on `pmiss`, `perror` and `ppath`
#' that have no prior in a message.
#'
#' See them with [epidist::epidist_prior()] and change them with the `prior`
#' argument of [epidist::epidist()].
#'
#' A prior with no `dpar` applies only to `mu`. A random effect, such as
#' `(1 | district)`, has a standard deviation in each formula that uses it, so
#' set a prior for each, for example `brms::prior(normal(0, 0.5), class =
#' "sd", dpar = "shapehosp")`. Any you leave out keeps the `brms` default,
#' which is very wide on the log scale. [brms::prior_summary()] shows the
#' prior each one got.
#'
#' @param data A data frame with one row per individual.
#' @param delays A [epidisttree_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. A list-column
#'   gives each individual's possible pathways, and `NA` means any pathway.
#'   Recorded events narrow them. See Details. The column is kept, so it can
#'   also be used in formulas.
#' @param obs_date The date the line list was extracted, or the name of a
#'   column of per-row extraction dates. `NULL` (the default) uses the latest
#'   recorded date. `Inf`, for all rows or for some rows of a column, is no
#'   right censoring or truncation. As in [epidist::as_epidist_linelist_data()],
#'   `obs_date` is a date. See Details.
#' @param last_contact Optional name of a column of per-row dates. The last
#'   contact date is the last day a person's events can be recorded. It is
#'   for follow-up data, where a person can leave contact before `obs_date`.
#'   Events can still happen after it, but they are not recorded. An
#'   unrecorded event after it may or may not have happened, so it does
#'   not inform the delays. An unrecorded event on or before it is
#'   missing or has not happened, as for any row. Every recorded date must be
#'   on or before it, and one after it is an error. The exception is the root
#'   event when `entry` is not given, as it then puts the person in the line
#'   list. A date known to a range counts by its first day. A wrong record is
#'   of an event that happened by the last contact date, and its date falls on
#'   a day up to it. This does not hold for a wrong record of `entry`, or of
#'   the root event when `entry` is not given. That event only needs to have
#'   happened by `obs_date`, and its wrong date falls on any day of the
#'   window. `NA` in a row, and `NULL` (the default), censors the row at its
#'   `obs_date`. Entry into the line list is still truncated at `obs_date`,
#'   as only people in the line list have a last contact date. The last contact
#'   date must depend only on recorded information, such as a recorded date.
#'   It must not depend on when unrecorded events happened, or the delays are
#'   biased. It must be on or before the row's `obs_date`, and on or after
#'   its first recorded date and the recorded date of `entry`. A row censored
#'   before its `obs_date` does not share its calculations with other rows.
#' @param upper Optional named character vector giving, for some events, the
#'   name of a column of the last day of an interval. By default an event
#'   takes the column `<event>_upr` if `data` has one, as `epidist` names
#'   the upper bound of an interval. The event's own column is then the first
#'   day. An event known only to a range of days, such as a week of onset,
#'   has its first and last day in the two columns. `NA` in the last day
#'   column, or a last day equal to the first, is a single date. The last
#'   day is included in the interval, so it must be on or after the first.
#'   A last day after the row's `obs_date` is set to it, with a message.
#'   A row with a range does not share its calculations with other rows (see
#'   Details)
#'   - when it is censored by `last_contact` before its `obs_date`.
#'   - when its pathway has more than two delays in sequence.
#'   - when an event after the first starts two or more delays.
#'   - when `quad_nodes` applies to one of its events.
#' @param date_min The earliest date an erroneous date can take, and the
#'   first day of the root window (see Details). Defaults to the earliest
#'   day any row's root can fall on, or the earliest recorded date if that is
#'   earlier. A row with a recorded root has it on that date. A row without
#'   one has its root on or after each recorded date less the longest sum of
#'   maximum delays along the path to that event. Erroneous dates are
#'   uniform over `date_min` to the row's observation time, or to the latest
#'   recorded date when that is `Inf`. So the default often starts well
#'   before any wrong date could fall, which makes `perror` too low and can
#'   make the delays look a little too variable. Set `date_min` to the
#'   outbreak start when it is known.
#' @param max_delay Maximum length of each delay in days. A delay is
#'   truncated to `0` to `max_delay - 1` days. One number for every delay,
#'   or a vector named by the delay names of `delays` with one for each.
#'   `NULL` (the default) sets each from its recorded delays, allowing for
#'   delays the observation date cuts short (see Details). Give it to set
#'   each maximum yourself. It also sets when a row is treated as not
#'   censored (see Details). A message counts the recorded delays of
#'   `max_delay` days or more. The model takes at least one of the two dates
#'   of each to be wrong. Raise `max_delay` if a delay can truly be that
#'   long, and leave it if such a delay must be a wrong date.
#' @param obs_time_threshold Ratio of the default `max_delay` of each delay
#'   to the 95th percentile of its recorded delays, where the argument of
#'   the same name in [epidist::as_epidist_marginal_model()] scales the
#'   longest delay. Must be finite and at least 1.
#'   Default is 2. Through the default `max_delay` it also sets when a row
#'   is treated as not censored (see Details). Not used when `max_delay`
#'   is given.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default), or the name of
#'   the root event, conditions each individual on at least one recorded date
#'   on or before the observation time. This suits a line list that adds
#'   events as they are reported. Name a later event, such as `"hosp"`, for a
#'   line list defined by that event.
#' @param primary The distribution of each primary event within its day, and
#'   the prior on the date of the root event. `"curve"` (the default) is
#'   uniform within the day, with a smooth root curve over calendar time as
#'   the prior on the root's date. `"uniform"` is uniform within the day
#'   with a flat prior on the root's date, the prior of `chronofix`.
#'   `"expgrowth"` adds the growth rate `pgrowth` as a distributional
#'   parameter for both. See Details.
#' @param root_curve Optional fixed root curve, a data frame with columns
#'   `date` and `incidence` covering every day of the root window, for
#'   example from `epinowcast` or `EpiNow2`. It replaces the smooth curve of
#'   `primary = "curve"`, so `primary` must be `"curve"`. See Details.
#' @param quad_nodes Number of Gauss-Legendre nodes for the time within its
#'   day of an event whose time is shared by two or more delays. The
#'   nodes matter for an unrecorded event
#'   with recorded dates on at least two sides of it. Its delays are then
#'   integrated over its time rather than over each delay's own. The
#'   default `1` keeps the daily delay pmfs for every event. Set `5` to
#'   remove the downward bias in the delay sds that independent daily
#'   delays give when such events are common. Each gradient takes 2 to 5
#'   times as long at 5 nodes as at 1 on simulated line
#'   lists of 2000 people, and about 5 times as long on the Ebola line list.
#'   Giving every person in the Ebola line list a last contact date makes a
#'   gradient at 5 nodes take about 12 times as long again.
#'   The draws of dates use the same nodes as the fit. The counts from
#'   `posterior_predict()` and `posterior_epred()` use daily delays, and
#'   differ very little.
#' @param id Optional name of an identifier column, carried through.
#' @param ... Arguments passed to the method for `data`.
#' @return A data frame of class `epidist_tree_model`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05"))
#' )
#' # A few rows give too few delays for a default `max_delay`, so set it
#' # Observed up to the latest recorded date
#' as_epidist_tree_model(ll, delays, max_delay = 10)
#' # Observed up to a later date
#' as_epidist_tree_model(
#'   ll, delays,
#'   obs_date = as.Date("2025-01-10"), max_delay = 10
#' )
#' # No right censoring or truncation
#' as_epidist_tree_model(ll, delays, obs_date = Inf, max_delay = 10)
as_epidist_tree_model <- function(data, ...) {
  UseMethod("as_epidist_tree_model")
}

#' @rdname as_epidist_tree_model
#' @export
as_epidist_tree_model.default <- function(data, ...) {
  return(cli_abort(
    "{.arg data} must be a data frame with one row per individual, not
    {.cls {class(data)}}."
  ))
}

#' Set the attributes of the model data
#' @inheritParams as_epidist_tree_model
#' @param out The model columns.
#' @param st The tree structure.
#' @param win The root window from [.edt_root_window()].
#' @param paths Bit mask of each row's possible pathways.
#' @return `out` with the attributes of an `epidist_tree_model`.
#' @keywords internal
.edt_model_attrs <- function(out, delays, st, win, max_delay, entry, primary,
                             quad_nodes, paths, root_curve) {
  attr(out, "delays") <- delays
  attr(out, "structure") <- st
  attr(out, "obs_date") <- .Date(win$end)
  attr(out, "date_min") <- .Date(win$start)
  attr(out, "max_delay") <- max_delay
  attr(out, "entry") <- entry
  attr(out, "primary") <- primary
  attr(out, "quad_nodes") <- quad_nodes
  # Whether some row has more than one possible pathway.
  attr(out, "edt_open") <- any(.edt_is_open(paths))
  if (primary == "curve") {
    attr(out, "edt_W") <- as.integer(win$root_end - win$start + 1L)
  }
  if (!is.null(root_curve)) {
    attr(out, "root_lq") <- .edt_fixed_curve(
      root_curve, win$start, win$root_end
    )
  }
  return(out)
}

#' @rdname as_epidist_tree_model
#' @export
as_epidist_tree_model.data.frame <- function(
  data,
  delays,
  pathway = NULL,
  obs_date = NULL,
  date_min = NULL,
  max_delay = NULL,
  obs_time_threshold = 2,
  entry = NULL,
  primary = c("curve", "uniform", "expgrowth"),
  root_curve = NULL,
  id = NULL,
  quad_nodes = .edt_default_nodes,
  last_contact = NULL,
  upper = NULL,
  ...
) {
  if (...length() > 0) {
    cli_abort("unused argument{?s} {.arg {names(list(...))}}.")
  }
  assert_data_frame(data, min.rows = 1)
  assert_class(delays, "epidisttree_delays")
  assert_number(obs_time_threshold, lower = 1, finite = TRUE)
  assert_count(quad_nodes, positive = TRUE)
  quad_nodes <- as.integer(quad_nodes)
  assert_character(primary)
  primary <- match.arg(primary)
  .edt_check_root_curve(root_curve, primary)
  st <- .edt_delay_structure(delays)
  .edt_offset_dpars(st$events)
  entry <- .edt_check_entry(entry, st)
  assert_string(id, null.ok = TRUE)
  assert_names(names(data), must.include = c(st$events, id))
  date_mat <- .edt_date_matrix(data, st$events)
  upper <- .edt_upper_columns(data, st$events, upper)
  upper_mat <- .edt_upper_matrix(data, upper, date_mat, obs_date)
  resolved <- .edt_resolve_pathway(data, pathway, st, date_mat)
  g <- resolved$g
  paths <- resolved$paths
  if (!is.null(pathway)) {
    # Formulas see each row's first possible pathway.
    data[[pathway]] <- st$pathways[g]
  }
  n_obs <- rowSums(!is.na(date_mat))
  if (any(n_obs == 0)) {
    cli_inform(
      "Dropping {sum(n_obs == 0)} row{?s} with no recorded dates."
    )
  }
  keep <- n_obs > 0
  data <- data[keep, , drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  upper_mat <- upper_mat[keep, , drop = FALSE]
  g <- g[keep]
  paths <- paths[keep]
  max_delay <- if (is.null(max_delay)) {
    row_obs <- .edt_obs_time(obs_date, data, upper_mat)
    .edt_check_entry_default(entry, st, row_obs)
    .edt_default_max_delay(
      date_mat, g, st, obs_time_threshold, delays$name,
      row_obs = .edt_follow_time(last_contact, data, row_obs), paths = paths
    )
  } else {
    .edt_check_max_delay(max_delay, delays$name)
  }
  win <- .edt_root_window(
    data, date_mat, obs_date, date_min,
    min(.edt_root_first(date_mat, paths, st, max_delay)),
    paths, st, max_delay, upper_mat
  )
  if (is.null(date_min)) {
    first <- .Date(win$start)
    cli_inform(c(
      "Starting the root window and the range of wrong dates on
      {.val {first}}, the earliest day a root can fall on.",
      i = "Give {.arg date_min} to start it on another day."
    ))
  }
  # Fewer than four days say too little about the shape of a curve.
  if (primary == "curve" && is.null(root_curve) &&
    win$root_end - win$start + 1L < 4L) {
    cli_inform(
      "The root window is too short for a curve, so the root prior is flat."
    )
    primary <- "uniform"
  }
  out <- .edt_model_columns(
    data, date_mat, g, win,
    smooth = primary == "curve" && is.null(root_curve),
    upper_mat = upper_mat, upper = upper
  )
  out$edt_tcens <- .edt_censor_time(
    last_contact, data, date_mat, win, out, st, entry
  )
  .edt_inform_uncensored(out, g, st, max_delay)
  out$edt_paths <- paths
  out$edt_unit <- seq_len(nrow(out))
  if (!is.null(id)) out$.id <- data[[id]]
  attr(out, "edt_pathway_col") <- pathway

  out <- .edt_model_attrs(
    out, delays, st, win, max_delay, entry, primary, quad_nodes, paths,
    root_curve
  )
  .edt_inform_over_max(out)
  out <- new_epidist_tree_model(
    .edt_set_attrs(tibble::as_tibble(out), .edt_extra_attrs(out))
  )
  epidist::assert_epidist(out)
  return(out)
}

#' Build `newdata` for the `epidisttree` model
#'
#' The `epidisttree` method of [epidist::epidist_newdata()]. It expands the
#' variables given in `...` into a grid, as [tidyr::expand()] does, and
#' copies the model's own columns from the first row of `data`, with a
#' weight `n` of one. Pass the result as `newdata` to
#' [epidisttree_prob_draws()].
#'
#' @param data An `epidist_tree_model` from
#'   [as_epidist_tree_model()].
#' @param ... Variables to expand into a grid, passed to [tidyr::expand()].
#'   Supply the variables used in the model's formulas. Supply none for an
#'   intercept-only model.
#' @return A `tibble` of `newdata` ready to predict from.
#' @family epidisttree_model
#' @method epidist_newdata epidist_tree_model
#' @importFrom epidist epidist_newdata
#' @export
#' @examples
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05")),
#'   site = c("a", "b")
#' )
#' data <- as_epidist_tree_model(ll, delays, max_delay = 10)
#' epidist::epidist_newdata(data)
#' epidist::epidist_newdata(data, site)
epidist_newdata.epidist_tree_model <- function(data, ...) {
  out <- tidyr::expand(as.data.frame(data), ...)
  own <- c(
    ".anchor", ".obs_date", .edt_vint_cols(attr(data, "structure")),
    "edt_paths", "root_day", "y"
  )
  own <- setdiff(intersect(own, names(data)), names(out))
  for (col in own) {
    out[[col]] <- rep(data[[col]][1], nrow(out))
  }
  out$n <- 1
  return(out)
}

#' Class constructor for `epidist_tree_model` objects
#'
#' Sets the class only. [as_epidist_tree_model()] builds the columns
#' and attributes the model needs, so use it to prepare a line list. As in
#' `epidist`, the `epidist_data` class follows the model class and the
#' classes `data` already has, such as `tbl_df`, are kept.
#'
#' @param data A data frame to convert.
#' @return An object of class `epidist_tree_model` and
#'   `epidist_data`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' data <- as_epidist_tree_model(ll, delays, max_delay = 10)
#' # Restore the class after an operation that drops it
#' new_epidist_tree_model(as.data.frame(data))
new_epidist_tree_model <- function(data) {
  assert_data_frame(data)
  model <- "epidist_tree_model"
  class(data) <- c(
    model, "epidist_data", setdiff(class(data), c(model, "epidist_data"))
  )
  return(data)
}

#' Columns the `epidisttree` model passes to Stan
#'
#' Their order is the order of the `vint` variables in the model.
#' The last days, the possible pathways and the unit of each row are kept
#' with the data but not passed to the likelihood.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return Character vector of column names.
#' @keywords internal
.edt_vint_cols <- function(st) {
  n_e <- length(st$events)
  return(c(
    "edt_pathway", "edt_tobs", "edt_tcens", "edt_tref", "edt_win",
    "edt_ewin",
    paste0("edt_d", seq_len(n_e)), "edt_stratum", "edt_curve",
    paste0("edt_u", seq_len(n_e)), "edt_paths", "edt_unit"
  ))
}

#' Check an `epidist_tree_model` object
#'
#' Checks that the columns the likelihood reads, `y` and `n` are present,
#' that the columns the likelihood reads are whole numbers without missing
#' values, and that `n` is not negative.
#'
#' @inheritParams epidist::assert_epidist
#' @param ... Not used.
#' @returns `NULL`, invisibly, or an error.
#' @family epidisttree_model
#' @method assert_epidist epidist_tree_model
#' @importFrom epidist assert_epidist
#' @export
assert_epidist.epidist_tree_model <- function(data, ...) {
  assert_data_frame(data)
  cols <- .edt_vint_cols(attr(data, "structure"))
  assert_names(names(data), must.include = c(cols, "y", "n"))
  for (col in cols) {
    assert_integerish(data[[col]], any.missing = FALSE)
  }
  assert_numeric(data$n, lower = 0)
  return(invisible(NULL))
}

#' Check if an object is an `epidist_tree_model`
#' @param data An object.
#' @return A logical.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' is_epidist_tree_model(as_epidist_tree_model(ll, delays, max_delay = 10))
#' is_epidist_tree_model(ll)
is_epidist_tree_model <- function(data) {
  return(inherits(data, "epidist_tree_model"))
}

#' The `epidisttree` model as an `epidist` model type
#'
#' `epidisttree` registers a model for line lists with several event dates per
#' individual as an [epidist::epidist()] model type. True event dates are
#' linked by delays on a tree. A recorded
#' date is wrong with probability `perror`, in which case its error family
#' sets where it falls (see [epidisttree_family()]). Dates may be missing.
#' Rather than sampling the true dates and error indicators, the likelihood
#' sums over them, so the model
#' can be fitted by `brms` with Hamiltonian Monte Carlo.
#'
#' The distributional parameters are:
#' - the location and second parameter of each delay (see
#'   [epidisttree_delays()]).
#' - `perror` and `pmiss` (logit link).
#' - an offset to each for every event, `perror<event>` and `pmiss<event>`
#'   (identity link, on the logit scale).
#' - the parameters of the error family, `errorscale`, `errorsd` and the mixing
#'   weights `errortheta<family>` (see [epidisttree_family()]).
#' - `pgrowth` (identity link, with `primary = "expgrowth"`).
#' - `lroot`, the log root curve (with `primary = "curve"`).
#'
#' Each takes a `brms` formula, for example
#' `brms::bf(mu ~ 1, muhospdeath ~ age, perror ~ site)`. The `perror` and
#' `pmiss` formulas apply to every event. An offset's formula adds terms for
#' its event alone, for example
#' `brms::bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)`.
#' That age effect needs a prior from you (see [as_epidist_tree_model()]).
#' An offset is fixed at `0` unless the formula names it.
#'
#' Every delay is discretised to daily dates with the double censored
#' distributions of `primarycensored`, truncated at `max_delay`. With
#' `quad_nodes = 1`, the delays on either side of an unrecorded event each
#' have their own time within its day.
#'
#' @name epidisttree-model
#' @family epidisttree_model
NULL

#' Attributes of an `epidist_tree_model` kept with a fit
#' @return Character vector of attribute names.
#' @keywords internal
.edt_attrs <- function() {
  return(c(
    "delays", "structure", "obs_date", "date_min",
    "max_delay", "primary", "quad_nodes",
    "entry", "edt_W", "root_lq", "edt_fixed", "error", "error_reach"
  ))
}

#' The settings of an `epidisttree` model
#'
#' The settings are the attributes named in [.edt_attrs()]. Data keep them
#' as attributes. The family keeps them in `epidisttree`, as do a fit and a
#' `brmsprep` through their family.
#' @param x An `epidist_tree_model`, or anything
#'   [.edt_family_info()] takes.
#' @param fit `NULL`, or anything [.edt_family_info()] takes. Its delays,
#'   which carry the fitted families, replace those of `x`.
#' @return A named list.
#' @keywords internal
.edt_info <- function(x, fit = NULL) {
  info <- if (is.data.frame(x)) attributes(x) else .edt_family_info(x)
  info <- info[intersect(.edt_attrs(), names(info))]
  if (!is.null(fit)) {
    fam <- .edt_family_info(fit)
    info[c("delays", "error", "error_reach")] <- fam[
      c("delays", "error", "error_reach")
    ]
  }
  return(info)
}

#' What the `epidisttree` family keeps of a model
#'
#' @param x An `epidisttree` family, or an object with one as its `family`,
#'   such as a `brmsfit` or a `brmsprep`.
#' @return The settings in [.edt_attrs()] and `spec`, the output of
#'   [.edt_dpar_spec()].
#' @keywords internal
.edt_family_info <- function(x) {
  # A family's own `family` element is its name.
  fam <- if (is.list(x$family)) x$family else x
  info <- fam$epidisttree
  if (is.null(info)) {
    cli_abort(
      "Not from an {.cls epidist_tree_model}: no settings in the family."
    )
  }
  return(info)
}

#' Set attributes from a list
#'
#' @param x An object.
#' @param attrs A named list of attributes.
#' @param overwrite Whether to replace attributes `x` already has.
#' @return `x` with the attributes set.
#' @keywords internal
.edt_set_attrs <- function(x, attrs, overwrite = TRUE) {
  for (a in names(attrs)) {
    if (overwrite || is.null(attr(x, a))) attr(x, a) <- attrs[[a]]
  }
  return(x)
}

#' Attributes of a data frame other than its names, row names and class
#'
#' @param x A data frame.
#' @return A named list.
#' @keywords internal
.edt_extra_attrs <- function(x) {
  attrs <- attributes(x)
  return(attrs[setdiff(names(attrs), c("names", "row.names", "class"))])
}
