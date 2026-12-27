# Simulating from the model's formula, with true values named as in the fit.

form_delays <- function() {
  return(epidisttree_delays(c("onset", "onset"), c("report", "hosp")))
}

form_people <- function(n = 60) {
  return(data.frame(
    age = rep_len(c("old", "young"), n),
    district = rep_len(c("East End", "north", "west"), n),
    second = rep_len(c("north", "west", "East End", "north"), n),
    x = seq(0, 1, length.out = n),
    z = rep_len(c(0.1, 0.9, 0.5, 0.3, 0.7), n),
    dose = factor(rep_len(1:3, n), ordered = TRUE), stringsAsFactors = FALSE
  ))
}

sim_formula <- function(formula, values, data = form_people(), ...) {
  withr::local_seed(1)
  return(suppressMessages(simulate_epidisttree(
    data = data, delays = form_delays(), formula = formula, values = values,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"), ...
  )))
}

both <- list(
  mean = c(onsetreport = 3, onsethosp = 5),
  sd = c(onsetreport = 2, onsethosp = 3)
)

# The parameters of each person, from the values asked for and zero for the
# rest, with any values drawn.
formula_pars <- function(formula, values = NULL, ..., people = form_people()) {
  call_args <- list(
    data = people, delays = form_delays(), formula = formula,
    family = brms::lognormal(), start = as.Date("2025-01-01"),
    end = as.Date("2025-02-01"), ...
  )
  withr::local_seed(2)
  fit <- suppressWarnings(do.call(.edt_unsampled_fit, call_args))
  need <- .edt_needed_values(fit)$variable
  given <- stats::setNames(rep(0.5, length(need)), need)
  given[names(values)] <- values
  drawn <- .edt_draw_values(fit, given)
  prep <- suppressWarnings(
    .edt_prepare(.edt_one_draw(fit$object, drawn), fit$rows)$prep
  )
  return(list(
    need = need, values = drawn, prep = prep,
    dpar = function(dpar) {
      return(.edt_get_dpar(prep, dpar, seq_len(nrow(fit$rows))))
    }
  ))
}

test_that("covariates and group effects give each person their parameters", {
  skip_on_cran()
  p <- form_people()
  out <- formula_pars(
    brms::bf(mu ~ 1, muonsethosp ~ age + (1 + x | district), pmiss ~ age),
    c(
      b_muonsethosp_Intercept = 1.5, b_muonsethosp_ageyoung = -0.5,
      sd_district__muonsethosp_Intercept = 0.3
    )
  )
  expect_true(all(c(
    "sd_district__muonsethosp_x",
    "cor_district__muonsethosp_Intercept__muonsethosp_x"
  ) %in% out$need))
  expect_false(any(startsWith(out$need, "r_")))
  r <- function(coef) {
    level <- sub(" ", ".", p$district, fixed = TRUE)
    return(unname(out$values[
      paste0("r_district__muonsethosp[", level, ",", coef, "]")
    ]))
  }
  expect_equal(
    out$dpar("muonsethosp"),
    1.5 - 0.5 * (p$age == "young") + r("Intercept") + r("x") * p$x,
    tolerance = 1e-8
  )
  expect_equal(
    out$dpar("pmiss"), stats::plogis(0.5 + 0.5 * (p$age == "young")),
    tolerance = 1e-8
  )
})

test_that("group effects have the standard deviations and correlation given", {
  skip_on_cran()
  n <- 4000
  data <- data.frame(
    g = sprintf("g%04d", seq_len(n)), x = 0.5,
    stringsAsFactors = FALSE
  )
  fit <- .edt_unsampled_fit(
    data, form_delays(), brms::bf(mu ~ x + (1 + x | g)),
    family = brms::lognormal(),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  values <- c(
    sd_g__Intercept = 0.5, sd_g__x = 2, cor_g__Intercept__x = -0.6
  )
  withr::local_seed(3)
  drawn <- .edt_draw_values(fit, values)
  r <- matrix(drawn[startsWith(names(drawn), "r_g[")], n)
  expect_equal(apply(r, 2, stats::sd), c(0.5, 2), tolerance = 0.05)
  expect_equal(stats::cor(r)[1, 2], -0.6, tolerance = 0.05)
})

test_that("other group terms are drawn and used", {
  skip_on_cran()
  p <- form_people()
  shared <- formula_pars(
    brms::bf(mu ~ (1 | i | district), pmiss ~ (1 | i | district))
  )
  expect_true(
    "cor_district__Intercept__pmiss_Intercept" %in% shared$need
  )
  expect_length(unique(shared$dpar("mu")), 3)
  student <- formula_pars(
    brms::bf(mu ~ (1 | gr(district, dist = "student"))), c(df_district = 4)
  )
  expect_length(unique(student$dpar("mu")), 3)
  mm <- formula_pars(brms::bf(mu ~ (1 | mm(district, second))))
  r <- mm$values[startsWith(names(mm$values), "r_mmdistrictsecond[")]
  names(r) <- sub(".*\\[(.*),.*", "\\1", names(r))
  at <- function(x) unname(r[sub(" ", ".", x, fixed = TRUE)])
  expect_equal(
    mm$dpar("mu"), 0.5 + (at(p$district) + at(p$second)) / 2,
    tolerance = 1e-8
  )
  # A group whose effects vary more for some of its levels.
  by <- formula_pars(
    brms::bf(mu ~ (1 | gr(x, by = age))),
    c("sd_x__Intercept:ageold" = 0, "sd_x__Intercept:ageyoung" = 1)
  )
  expect_true(all(by$dpar("mu")[p$age == "old"] == 0.5))
  expect_length(unique(by$dpar("mu")[p$age == "young"]), 30)
})

test_that("smooths, Gaussian processes and monotonic terms are drawn", {
  skip_on_cran()
  withr::local_seed(1)
  p <- form_people()
  formulas <- list(
    brms::bf(mu ~ s(x, k = 4)), brms::bf(mu ~ s(x, by = age, k = 4)),
    brms::bf(mu ~ t2(x, z)), brms::bf(mu ~ gp(x)),
    brms::bf(mu ~ gp(x, by = age, k = 5, c = 5 / 4))
  )
  for (formula in formulas) {
    out <- formula_pars(formula)
    expect_false(any(grepl("^(s|zgp)_", out$need)))
    expect_true(any(grepl("^(s|zgp)_", names(out$values))))
    expect_gt(length(unique(round(out$dpar("mu"), 8))), 25)
    expect_true(all(is.finite(out$dpar("mu"))))
  }
  mo <- formula_pars(
    brms::bf(mu ~ mo(dose)),
    c(
      b_Intercept = 1, bsp_modose = 0.4, "simo_modose1[1]" = 0.25,
      "simo_modose1[2]" = 0.75
    )
  )
  expect_equal(
    mo$dpar("mu"), 1 + 0.4 * 2 * c(0, 0.25, 1)[as.integer(p$dose)],
    tolerance = 1e-8
  )
})

test_that("a smooth is as wiggly as its standard deviation", {
  skip_on_cran()
  fit <- .edt_unsampled_fit(
    form_people(), form_delays(), brms::bf(mu ~ s(x, k = 20)),
    family = brms::lognormal(),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  withr::local_seed(1)
  s <- replicate(200, {
    v <- .edt_draw_values(fit, c(sds_sx_1 = 3))
    return(v[startsWith(names(v), "s_")])
  })
  expect_equal(stats::sd(s), 3, tolerance = 0.05)
})

test_that("non-linear formulas and offsets are followed", {
  skip_on_cran()
  p <- form_people()
  nl <- formula_pars(
    brms::bf(mu ~ a * exp(-b * x), a ~ age, b ~ 1, nl = TRUE),
    c(b_a_Intercept = 2, b_a_ageyoung = -1, b_b_Intercept = 0.7)
  )
  expect_equal(
    nl$dpar("mu"), (2 - (p$age == "young")) * exp(-0.7 * p$x),
    tolerance = 1e-8
  )
  offset <- formula_pars(
    brms::bf(mu ~ 0 + offset(log(4 + 2 * (age == "old"))))
  )
  expect_equal(
    offset$dpar("mu"), log(4 + 2 * (p$age == "old")),
    tolerance = 1e-8
  )
})

test_that("a call without values lists every name needed", {
  skip_on_cran()
  formula <- brms::bf(mu ~ 1, muonsethosp ~ age + (1 | district))
  err <- expect_error(sim_formula(formula, NULL), "b_Intercept")
  text <- conditionMessage(err)
  for (nm in c(
    "b_muonsethosp_Intercept", "b_muonsethosp_ageyoung",
    "sd_district__muonsethosp_Intercept", "b_sigma_Intercept"
  )) {
    expect_match(text, paste0(nm, " = "), fixed = TRUE)
  }
  expect_no_match(text, "r_district")
  expect_no_match(text, "b_pmiss")
  expect_error(
    sim_formula(brms::bf(mu ~ 1), c(b_muhosp_Intercept = 1),
      mean = both$mean,
      sd = both$sd
    ),
    "b_muhosp_Intercept"
  )
  expect_error(sim_formula(brms::bf(mu ~ 1), c(1, 2)), "names")
  expect_error(sim_formula(brms::bf(mu ~ ar(gr = district)), NULL), "ar")
  data <- form_people()
  data$err <- 0.1
  expect_error(
    sim_formula(brms::bf(mu ~ me(x, err)), NULL, data = data), "me"
  )
})

test_that("the other arguments give what the formula leaves out", {
  skip_on_cran()
  sim <- sim_formula(
    brms::bf(mu ~ 1, muonsethosp ~ age),
    c(b_muonsethosp_Intercept = 1.5, b_muonsethosp_ageyoung = -0.5),
    mean = c(onsetreport = 3), sd = c(onsetreport = 2),
    dpars = list(onsethosp = list(sigma = 0.4)),
    pmiss = c(onset = 0, report = 0.1, hosp = 0.3), perror = 0,
    obs_date = as.Date("2025-02-15")
  )
  report <- sim$true_delays[sim$true_delays$delay == "onset to report", ]
  expect_equal(report$mean, c(3, 3), tolerance = 1e-8)
  expect_equal(report$sd, c(2, 2), tolerance = 1e-8)
  hosp <- sim$true_delays[sim$true_delays$delay == "onset to hosp", ]
  expect_named(
    sim$true_delays, c("age", "delay", "delay_pathways", "mean", "sd")
  )
  mu <- c(old = 1.5, young = 1)[hosp$age]
  expect_equal(hosp$mean, unname(exp(mu + 0.4^2 / 2)), tolerance = 1e-8)
  probs <- unique(sim$true_probs[c("event", "pmiss", "perror")])
  expect_equal(probs$pmiss, c(0, 0.1, 0.3), tolerance = 1e-8)
  expect_identical(probs$perror, c(0, 0, 0))
  expect_false(anyNA(sim$observed$onset))
  # Both ways for one parameter is an error.
  expect_error(
    sim_formula(
      brms::bf(mu ~ 1, pmiss ~ age),
      c(b_pmiss_Intercept = 0, b_pmiss_ageyoung = 1),
      mean = both$mean, sd = both$sd, pmiss = 0.1
    ),
    "pmiss"
  )
})

test_that("each person's dates follow their own parameters", {
  skip_on_cran()
  n <- 6000
  data <- data.frame(
    age = rep(c("old", "young"), n / 2), id = n:1,
    stringsAsFactors = FALSE
  )
  sim <- sim_formula(
    brms::bf(mu ~ age, pmiss ~ age),
    c(
      b_Intercept = 1.5, b_ageyoung = -0.7, b_pmiss_Intercept = -2,
      b_pmiss_ageyoung = 1.5
    ),
    data = data, mean = c(onsethosp = 5), sd = c(onsethosp = 3),
    dpars = list(onsetreport = list(sigma = 0.4)), perror = 0,
    max_delay = Inf
  )
  expect_identical(names(sim$observed)[1:2], c("id", "pathway"))
  expect_true("age" %in% names(sim$observed))
  expect_true(all(sim$observed$age == data$age[n + 1 - sim$observed$id]))
  true <- sim$true
  lag <- tapply(as.numeric(true$report - true$onset), true$age, mean)
  report <- sim$true_delays[sim$true_delays$delay == "onset to report", ]
  expect_equal(
    as.vector(lag[report$age]), report$mean,
    tolerance = 0.03
  )
  all_listed <- tapply(is.na(sim$observed$hosp), sim$observed$age, mean)
  probs <- sim$true_probs[sim$true_probs$event == "hosp", ]
  # People with no recorded date are not in the line list.
  p <- probs$pmiss
  expect_equal(
    as.vector(all_listed[probs$age]), (p - p^3) / (1 - p^3),
    tolerance = 0.05
  )
})

test_that("the root curve can have a formula", {
  skip_on_cran()
  sim <- sim_formula(
    brms::bf(mu ~ 1, lroot ~ root_day), c(b_lroot_root_day = 0.2),
    data = form_people(3000), mean = both$mean, sd = both$sd
  )
  day <- as.numeric(sim$true$onset - as.Date("2025-01-01"))
  w <- exp(0.2 * 0:31)
  expect_equal(mean(day), sum(0:31 * w) / sum(w), tolerance = 0.05)
  smooth <- sim_formula(
    brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5)),
    c(bs_lroot_sroot_day_1 = 1, sds_lroot_sroot_day_1 = 1),
    mean = both$mean, sd = both$sd
  )
  expect_true(all(smooth$true$onset <= as.Date("2025-02-01")))
})

test_that("pathways follow their formula or are given", {
  skip_on_cran()
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  data <- data.frame(
    age = rep(c("old", "young"), 2000),
    stringsAsFactors = FALSE
  )
  sim <- function(...) {
    withr::local_seed(1)
    return(suppressMessages(simulate_epidisttree(
      delays = delays, mean = c(onsetdeath = 8), sd = c(onsetdeath = 4), ...,
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    )))
  }
  out <- sim(
    data = data, formula = brms::bf(mu ~ 1, ppathdead ~ age),
    values = c(b_ppathdead_Intercept = 1, b_ppathdead_ageyoung = -2),
    dpars = list(onsetreport = list(mu = 1, sigma = 0.5))
  )
  dead <- out$true_pathways[out$true_pathways$pathway == "dead", ]
  expect_equal(dead$prob, unname(
    stats::plogis(c(old = 1, young = -1))[dead$age]
  ), tolerance = 1e-8)
  share <- tapply(out$true$pathway == "dead", out$true$age, mean)
  expect_equal(as.vector(share[dead$age]), dead$prob, tolerance = 0.06)
  # Delays that differ by the pathway need each person's pathway.
  data$pathway <- rep(c("alive", "alive", "dead", "dead"), 1000)
  out <- sim(
    data = data, formula = brms::bf(mu ~ 0 + pathway),
    values = c(b_pathwayalive = 0.5, b_pathwaydead = 2),
    dpars = list(onsetreport = list(sigma = 0.2)), pmiss = 0
  )
  expect_identical(out$true$pathway, data$pathway)
  expect_null(out$true_pathways)
  lag <- as.numeric(out$true$report - out$true$onset)
  expect_equal(
    as.vector(tapply(lag, out$true$pathway, mean)),
    exp(c(0.5, 2) + 0.2^2 / 2),
    tolerance = 0.03
  )
})

test_that("true_pars has the values given and drawn", {
  skip_on_cran()
  sim <- sim_formula(
    brms::bf(mu ~ 1 + (1 | district)),
    c(b_Intercept = 1, sd_district__Intercept = 0.5),
    mean = c(onsethosp = 5), sd = c(onsethosp = 3),
    dpars = list(onsetreport = list(sigma = 0.5))
  )
  pars <- sim$true_pars
  expect_named(pars, c("variable", "value"))
  expect_identical(pars$value[pars$variable == "b_Intercept"], 1)
  expect_equal(
    pars$value[pars$variable == "b_sigma_Intercept"], log(0.5),
    tolerance = 1e-8
  )
  expect_identical(sum(startsWith(pars$variable, "r_district[")), 3L)
  # Group effects can be given in place of drawn.
  given <- sim_formula(
    brms::bf(mu ~ 1 + (1 | district)),
    c(
      b_Intercept = 1, sd_district__Intercept = 0.5,
      "r_district[north,Intercept]" = 2
    ),
    mean = c(onsethosp = 5), sd = c(onsethosp = 3),
    dpars = list(onsetreport = list(sigma = 0.5))
  )$true_pars
  at <- given$variable == "r_district[north,Intercept]"
  expect_identical(given$value[at], 2)
})

test_that("data without a formula keeps its covariates", {
  data <- form_people()
  withr::local_seed(1)
  sim <- simulate_epidisttree(
    data = data, delays = form_delays(), mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  withr::local_seed(1)
  plain <- simulate_epidisttree(
    nrow(data), form_delays(),
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  expect_identical(sim$true$onset, plain$true$onset)
  expect_true(all(names(data) %in% names(sim$observed)))
  expect_error(
    simulate_epidisttree(
      5, form_delays(),
      mean = c(3, 5), sd = c(2, 3), data = data,
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    ),
    "data"
  )
})

test_that("a delay far longer than its maximum stops", {
  withr::local_seed(1)
  expect_error(
    simulate_epidisttree(
      5, form_delays(),
      mean = c(3, 1e5), sd = c(2, 1),
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    ),
    "max_delay"
  )
})

test_that("growth can come from the formula, a fixed value or the argument", {
  mean_day <- function(formula, ...) {
    set.seed(1)
    sim <- suppressMessages(simulate_epidisttree(
      n = 4000, delays = form_delays(), formula = formula,
      mean = c(3, 5), sd = c(2, 3), pmiss = 0, perror = 0,
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01"), ...
    ))
    return(mean(as.numeric(sim$true$onset - as.Date("2025-01-01"))))
  }
  w <- exp(0.2 * 0:31)
  expected <- sum(0:31 * w) / sum(w)
  pgrowth <- brms::bf(mu ~ 1, pgrowth ~ 1)
  expect_lt(abs(mean_day(brms::bf(mu ~ 1), pgrowth = 0.2) - expected), 0.4)
  expect_lt(abs(mean_day(pgrowth, pgrowth = 0.2) - expected), 0.4)
  expect_lt(abs(
    mean_day(pgrowth, values = c(b_pgrowth_Intercept = 0.2)) - expected
  ), 0.4)
  expect_lt(abs(mean_day(brms::bf(mu ~ 1, pgrowth = 0.2)) - expected), 0.4)
  expect_error(
    mean_day(
      brms::bf(mu ~ 1, lroot ~ root_day),
      values = c(b_lroot_root_day = 0.1), pgrowth = 0.2
    ),
    "pgrowth"
  )
})

one_formula <- function(formula, values = NULL, data = form_people(), ...) {
  call_args <- utils::modifyList(list(
    data = data, delays = form_delays(), formula = formula, values = values,
    mean = c(onsethosp = 5), sd = c(onsethosp = 3),
    dpars = list(onsetreport = list(sigma = 0.5)),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  ), list(...))
  return(suppressMessages(do.call(simulate_epidisttree, call_args)))
}

test_that("a formula with the pathway needs each person's pathway", {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  sim <- function(data) {
    return(simulate_epidisttree(
      data = data, delays = delays, formula = mu ~ 0 + pathway,
      values = c(b_pathwayalive = 0.5, b_pathwaydead = 2),
      mean = c(onsetdeath = 8), sd = c(onsetdeath = 4),
      dpars = list(onsetreport = list(sigma = 0.4)),
      start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
    ))
  }
  expect_error(sim(data.frame(x = 1:4)), "pathway.*column")
  expect_error(
    sim(data.frame(pathway = c("alive", NA), stringsAsFactors = FALSE)),
    "Every person needs a pathway"
  )
})

test_that("an argument cannot give what the formula fixes", {
  skip_on_cran()
  withr::local_seed(1)
  b <- c(b_Intercept = 1, b_ageyoung = -0.5)
  expect_error(
    one_formula(brms::bf(mu ~ age, pmiss = 0.1), b, pmiss = 0.3), "pmiss"
  )
  expect_error(
    one_formula(
      brms::bf(mu ~ 1, pgrowth = 0.1), c(b_Intercept = 1),
      pgrowth = 0.2
    ), "pgrowth"
  )
  out <- one_formula(brms::bf(mu ~ age, pmiss = 0.1), b)
  expect_identical(unique(out$true_probs$pmiss), 0.1)
  expect_error(
    one_formula(mu ~ age, b, mean = c(3, 5), sd = c(2, 3), dpars = NULL),
    "mu of onset to report"
  )
})

test_that("true values have to be possible", {
  skip_on_cran()
  b <- c(b_Intercept = 1)
  slopes <- c(b, sd_district__Intercept = 0.5, sd_district__x = 0.5)
  cor <- "cor_district__Intercept__x"
  expect_error(
    one_formula(mu ~ 1 + (1 | district), c(b, sd_district__Intercept = -1)),
    "sd_district__Intercept"
  )
  expect_error(
    one_formula(
      mu ~ 1 + (1 + x | district), c(slopes, stats::setNames(1.5, cor))
    ),
    cor
  )
  expect_error(
    one_formula(mu ~ mo(dose), c(
      b,
      bsp_modose = 0.2, "simo_modose1[1]" = 0.9, "simo_modose1[2]" = 0.9
    )),
    "simo_modose1"
  )
})

test_that("names the model uses cannot be covariates", {
  data <- cbind(form_people(), root_day = 1)
  expect_error(
    one_formula(mu ~ 1, c(b_Intercept = 1), data = data), "root_day"
  )
})

test_that("each value says which delay it is for", {
  skip_on_cran()
  expect_error(
    one_formula(mu ~ age), "intercept for mu of onset to report"
  )
})

test_that("true values raise no warnings about a fit", {
  skip_on_cran()
  withr::local_seed(1)
  b <- c(b_Intercept = 1, b_ageyoung = -0.5)
  expect_no_warning(one_formula(mu ~ age, b, perror = 1))
})

test_that("wrong dates follow each person's probability, scale and weights", {
  skip_on_cran()
  set.seed(1)
  n <- 20000
  out <- one_formula(
    brms::bf(
      mu ~ 1, perror ~ age, errorsd ~ age, errorthetanormal ~ age
    ),
    c(
      b_Intercept = 1, b_perror_Intercept = 0, b_perror_ageyoung = -2,
      b_errorsd_Intercept = log(1.5), b_errorsd_ageyoung = 1,
      b_errorthetanormal_Intercept = -2, b_errorthetanormal_ageyoung = 4
    ),
    data = data.frame(
      age = rep(c("old", "young"), each = n / 2), stringsAsFactors = FALSE
    ),
    error = c("uniform", "normal"), pmiss = 0
  )
  old <- out$true$age == "old"
  wrong <- out$error$onset
  expect_equal(mean(wrong[old]), 0.5, tolerance = 0.05)
  expect_equal(mean(wrong[!old]), stats::plogis(-2), tolerance = 0.1)
  # A uniform date is mostly far from the true date and a normal one is near.
  # Dates in the middle of the window have both sides open.
  day <- as.numeric(out$true$onset - as.Date("2025-01-01"))
  shift <- as.numeric(out$observed$onset - out$true$onset)
  middle <- wrong & day > 13 & day < 20
  far <- function(at) mean(abs(shift[middle & at]) > 12)
  expect_gt(far(old), 0.35)
  expect_lt(far(!old), 0.15)
  near <- function(at) {
    return(stats::sd(shift[middle & at & abs(shift) <= 12]))
  }
  expect_gt(near(!old), 3)
})

test_that("student group effects and process weights have their spread", {
  skip_on_cran()
  n <- 4000
  data <- data.frame(
    g = sprintf("g%04d", seq_len(n)), x = seq_len(n) %% 30,
    stringsAsFactors = FALSE
  )
  fit <- .edt_unsampled_fit(
    data, form_delays(), brms::bf(mu ~ (1 | gr(g, dist = "student"))),
    family = brms::lognormal(),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  withr::local_seed(1)
  r <- .edt_draw_values(fit, c(sd_g__Intercept = 1, df_g = 3))
  r <- r[startsWith(names(r), "r_")]
  q <- c(0.75, 0.99)
  expect_equal(
    unname(stats::quantile(abs(r), q)), stats::qt((1 + q) / 2, 3),
    tolerance = 0.1
  )
  gp <- .edt_unsampled_fit(
    data[1:300, ], form_delays(), brms::bf(mu ~ gp(x)),
    family = brms::lognormal(),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  )
  z <- replicate(50, {
    v <- .edt_draw_values(gp, c(sdgp_gpx = 1, lscale_gpx = 0.1))
    v[startsWith(names(v), "zgp_")]
  })
  expect_equal(stats::sd(z), 1, tolerance = 0.05)
})

test_that("an entry event works with a formula", {
  skip_on_cran()
  withr::local_seed(1)
  out <- one_formula(
    mu ~ age, c(b_Intercept = 1, b_ageyoung = -0.5),
    entry = "hosp", obs_date = as.Date("2025-01-20")
  )
  expect_true(all(out$true$hosp <= as.Date("2025-01-20")))
})

# How alike the districts are, in another order than their levels.
alike <- matrix(
  c(1, 0.8, 0.1, 0.8, 1, 0.3, 0.1, 0.3, 1), 3,
  dimnames = rep(list(c("west", "north", "East End")), 2)
)

test_that("group effects are drawn with a known covariance matrix", {
  skip_on_cran()
  p <- form_people()
  p$area <- ifelse(p$district == "west", "rural", "urban")
  effects <- function(term) {
    pars <- formula_pars(
      brms::bf(mu ~ 1) +
        brms::lf(stats::as.formula(paste("muonsethosp ~ 1 +", term))),
      people = p, data2 = list(A = alike)
    )
    return(pars$values[startsWith(names(pars$values), "r_")])
  }
  by_level <- function(x) matrix(x, 3)
  # The levels are sorted.
  levels <- c("East End", "north", "west")
  known <- unname(t(chol(alike[levels, levels])))
  for (term in c(
    "(1 | gr(district%s))", "(1 + x | gr(district%s))",
    "(1 | mm(district, second%s))"
  )) {
    plain <- by_level(effects(sprintf(term, "")))
    got <- by_level(effects(sprintf(term, ", cov = A")))
    expect_equal(got, known %*% plain, tolerance = 1e-8)
  }
  # The Student t scale of a level is its own, so it is not shared.
  student <- "(1 | gr(district%s, dist = 'student'))"
  normal <- by_level(effects("(1 | gr(district))"))
  scale <- by_level(effects(sprintf(student, ""))) / normal
  expect_equal(
    by_level(effects(sprintf(student, ", cov = A"))),
    scale * (known %*% normal),
    tolerance = 1e-8
  )
})

test_that("a known covariance and `by` are combined as brms does", {
  skip_on_cran()
  z <- withr::with_seed(4, matrix(stats::rnorm(6), 3))
  known <- unname(t(chol(alike)))
  levels <- structure(c("a", "b", "c"), by = c("u", "v", "v"))
  sds <- c(1, 3, 3)
  draw <- function(coefs, cor) {
    ranef <- data.frame(
      id = 1, group = "g", coef = coefs, dpar = "", nlpar = "", by = "s",
      dist = "gaussian", cov = "A", cor = cor,
      stringsAsFactors = FALSE
    )
    attr(ranef, "levels") <- list(g = levels)
    values <- unlist(lapply(coefs, function(x) {
      return(stats::setNames(c(1, 3), paste0("sd_g__", x, ":s", c("u", "v"))))
    }))
    variables <- paste0("r_g[", levels, ",", rep(coefs, each = 3), "]")
    return(matrix(withr::with_seed(
      4, .edt_draw_groups(ranef, values, variables, list(Lcov_1 = known))
    ), 3))
  }
  # brms scales each level after the covariance, unless the effects of a level
  # are correlated.
  one <- draw("Intercept", TRUE)
  expect_equal(one[, 1], sds * drop(known %*% z[, 1]), tolerance = 1e-8)
  expect_equal(
    draw(c("Intercept", "x"), FALSE), sds * (known %*% z),
    tolerance = 1e-8
  )
  expect_equal(
    draw(c("Intercept", "x"), TRUE), known %*% (sds * z),
    tolerance = 1e-8
  )
})

test_that("simulate_epidisttree() takes data2", {
  skip_on_cran()
  formula <- brms::bf(mu ~ 1, muonsethosp ~ 1 + (1 | gr(district, cov = A)))
  values <- c(
    b_muonsethosp_Intercept = 1.5, sd_district__muonsethosp_Intercept = 0.3
  )
  sim <- function(...) {
    return(sim_formula(
      formula, values,
      mean = c(onsetreport = 3), sd = c(onsetreport = 2),
      dpars = list(onsethosp = list(sigma = 0.5)), ...
    ))
  }
  out <- sim(data2 = list(A = alike))
  expect_named(out$observed, c(
    "id", "pathway", "onset", "report", "hosp", names(form_people())
  ), ignore.order = TRUE)
  drawn <- startsWith(out$true_pars$variable, "r_district__muonsethosp[")
  expect_identical(sum(drawn), 3L)
  expect_setequal(
    out$true_delays$district[out$true_delays$delay == "onset to hosp"],
    form_people()$district
  )
  expect_error(sim(), "'A' was not found")
  expect_error(sim(data2 = alike), "data2")
  expect_error(
    simulate_epidisttree(
      5, form_delays(),
      mean = both$mean, sd = both$sd, start = as.Date("2025-01-01"),
      end = as.Date("2025-02-01"), data2 = list(A = alike)
    ),
    "needs"
  )
})
