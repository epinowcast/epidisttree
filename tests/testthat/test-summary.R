# The printed formula of a fit leaves out what the package adds to it. The
# fits are empty, so nothing is compiled.

summary_fit <- function(formula = mu ~ 1, primary = "uniform",
                        as_model = as_epidist_tree_model) {
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0:7, NA),
    report = as.Date("2025-01-03") + c(0:7, 4),
    hosp = as.Date("2025-01-04") + c(NA, 1:8),
    age = c(1:8, 3) / 10,
    site = rep(c("a", "b", "c"), 3)
  )
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  return(suppressWarnings(suppressMessages(epidist::epidist(
    as_model(ll, delays, primary = primary, max_delay = 6),
    formula = formula, family = brms::lognormal(), empty = TRUE
  ))))
}

# The lines of the formula, from "Formula:" to "Data:", without indents.
formula_lines <- function(x) {
  out <- utils::capture.output(print(x))
  from <- grep("^Formula: ", out)
  to <- grep("^ *Data: ", out)
  return(trimws(sub("^Formula: ", "", out[from:(to - 1)])))
}

offset_names <- c(
  "perroronset", "perrorreport", "perrorhosp",
  "pmissonset", "pmissreport", "pmisshosp"
)

test_that("summary() leaves out the parameters the package fixes", {
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    fit <- summary_fit(as_model = as_model)
    lines <- formula_lines(summary(fit))
    expect_false(any(grepl(" = ", lines, fixed = TRUE)))
    expect_identical(lines[1], "y | vreal(n) + vint(...) ~ 1")
    expect_true(all(c("perror ~ 1", "pmiss ~ 1", "sigma ~ 1") %in% lines))
    expect_identical(formula_lines(fit), lines)
  }
})

test_that("summary() prints the values the user fixes", {
  fit <- summary_fit(brms::bf(mu ~ 1, perrorhosp = 0, pmissonset = 0.5))
  lines <- formula_lines(summary(fit))
  expect_setequal(
    grep(" = ", lines, fixed = TRUE, value = TRUE),
    c("perrorhosp = 0", "pmissonset = 0.5")
  )
})

test_that("summary() prints covariates, smooths and random effects", {
  fit <- summary_fit(
    brms::bf(mu ~ age + (1 | site), perror ~ s(age, k = 3), pmisshosp ~ age),
    primary = "curve"
  )
  lines <- formula_lines(summary(fit))
  expect_identical(lines[1], "y | vreal(n) + vint(...) ~ age + (1 | site)")
  expect_true(all(
    c("perror ~ s(age, k = 3)", "pmisshosp ~ age") %in% lines
  ))
  expect_true(any(startsWith(lines, "lroot ~ s(root_day")))
  expect_false(any(grepl("^\\w+ = ", lines)))
})

test_that("summary() leaves the formula of the fit as brms has it", {
  fit <- summary_fit()
  expect_identical(class(fit$formula), c("brmsformula", "bform"))
  expect_true(all(offset_names %in% names(fit$formula$pfix)))
  out <- summary(fit)
  expect_s3_class(out$formula, "brmsformula")
  expect_identical(out$formula$pfix, fit$formula$pfix)
  expect_identical(out$formula$formula, fit$formula$formula)
})

test_that("summary() prints the same for a saved and an updated fit", {
  fit <- summary_fit(brms::bf(mu ~ 1, perrorhosp = 0))
  lines <- formula_lines(fit)
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, file)
  expect_identical(formula_lines(readRDS(file)), lines)

  updated <- fit
  updated$formula <- brms::bf(fit$formula)
  expect_identical(formula_lines(updated), lines)
})

test_that("summary() of another epidist model is unchanged", {
  fit <- summary_fit()
  attr(fit, "epidist_model_class") <- "epidist_marginal_model"
  brms_summary <- utils::getS3method("summary", "brmsfit")
  expect_identical(summary(fit), brms_summary(fit))
})
