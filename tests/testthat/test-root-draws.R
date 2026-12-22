# The draws of the root curve, for a fit with one curve or one for each group.
# The parameters are set by hand, so the curves are known.

root_fit <- function(lroot) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    open_sim(40, 3, "curve"),
    formula = brms::bf(mu ~ 1, lroot), family = brms::lognormal(),
    empty = TRUE
  ))))
}

# The curve's predictor on the scale of `lroot`.
root_height <- function(day, grp = "a", age = 40) {
  return(sin(day / 4) + (grp == "b") * day / 10 + age * day / 1000)
}

local_known_draws <- function(ndraws = 3L, .env = parent.frame()) {
  local_mocked_bindings(
    prepare_predictions = function(object, newdata, ...) {
      vars <- all.vars(object$formula$pforms$lroot)
      return(newdata_prep(object, newdata, ndraws, function(dpar, rows) {
        if (dpar != "lroot") {
          return(default_dpar_values(dpar, rows))
        }
        return(root_height(
          rows$root_day,
          if ("grp" %in% vars) rows$grp else "a",
          if ("age" %in% vars) rows$age else 40
        ))
      }))
    },
    ndraws = function(x) ndraws,
    .package = "brms", .env = .env
  )
  local_mocked_bindings(
    epidist_draw_index = function(object, ndraws = NULL) toy_index(ndraws),
    .package = "epidist", .env = .env
  )
  return(invisible(NULL))
}

expect_curve <- function(draws, fit, ...) {
  days <- seq_len(.edt_info(fit)$edt_W) - 1L
  want <- exp(root_height(days, ...))
  want <- want / sum(want)
  for (each in split(draws, draws$.draw)) {
    expect_s3_class(each$date, "Date")
    expect_identical(as.integer(each$date - .edt_info(fit)$date_min), days)
    expect_equal(each$prior, want, tolerance = 1e-10)
  }
  return(invisible(NULL))
}

index_cols <- c(".row", ".chain", ".iteration", ".draw", "date", "prior")

test_that("root draws give the curve of every group", {
  fit <- root_fit(lroot ~ s(root_day, by = grp, k = 5) + grp)
  local_known_draws()
  out <- epidisttree_root_draws(fit)
  expect_s3_class(out, "tbl_df")
  expect_named(out, c("grp", index_cols))
  expect_setequal(out$grp, c("a", "b"))
  expect_identical(nrow(out), 2L * 3L * .edt_info(fit)$edt_W)
  for (g in c("a", "b")) {
    expect_curve(out[out$grp == g, ], fit, grp = g)
  }
  # A row of `.row` for each group.
  expect_identical(nrow(unique(out[c("grp", ".row")])), 2L)
})

test_that("root draws of one shared curve have no strata columns", {
  fit <- root_fit(lroot ~ s(root_day, k = 5))
  local_known_draws()
  out <- epidisttree_root_draws(fit, ndraws = 3)
  expect_named(out, index_cols)
  expect_identical(unique(out$.row), 1L)
  expect_curve(out, fit)
})

test_that("root draws are given at newdata, or for the variables in vars", {
  fit <- root_fit(lroot ~ s(root_day, k = 5) + grp + age:root_day)
  local_known_draws()
  rows <- fit$data[which(fit$data$n > 0)[c(7, 2)], ]
  out <- epidisttree_root_draws(fit, newdata = rows)
  expect_named(out, c("grp", "age", index_cols))
  for (i in 1:2) {
    at <- out[out$.row == i, ]
    expect_identical(unique(at$age), rows$age[i])
    expect_curve(at, fit, grp = rows$grp[i], age = rows$age[i])
  }
  # Every row of the fit, with those of the window, gives the individuals'.
  all_rows <- epidisttree_root_draws(fit, newdata = fit$data)
  expect_identical(max(all_rows$.row), sum(fit$data$n > 0))
  by_grp <- epidisttree_root_draws(fit, vars = "grp")
  expect_identical(max(by_grp$.row), 2L)
  ages <- unique(fit$data[c("grp", "age")])
  expect_identical(max(epidisttree_root_draws(fit)$.row), nrow(ages))
})

test_that("root draws leave out covariates the curve does not use", {
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    open_sim(40, 3, "curve"),
    formula = brms::bf(mu ~ age, lroot ~ s(root_day, k = 5) + grp),
    family = brms::lognormal(), empty = TRUE
  )))
  local_known_draws()
  out <- epidisttree_root_draws(fit)
  expect_named(out, c("grp", index_cols))
  expect_identical(max(out$.row), 2L)
})
