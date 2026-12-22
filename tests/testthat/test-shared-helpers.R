test_that("row sums of exponentials do not overflow", {
  x <- rbind(c(0, log(3)), c(1000, 1000), c(-1000, -Inf))
  expect_equal(
    .edt_row_log_sum_exp(x), c(log(4), 1000 + log(2), -1000),
    tolerance = 1e-12
  )
  expect_equal(
    exp(.edt_row_log_softmax(x)), rbind(c(0.25, 0.75), c(0.5, 0.5), c(1, 0)),
    tolerance = 1e-12
  )
})

test_that("the path from an event goes up to the root of its pathway", {
  st <- .edt_delay_structure(epidisttree_delays(
    c("onset", "hosp", "onset"), c("hosp", "death", "death"),
    pathway = list("ward", "ward", "home")
  ))
  path <- function(pathway, event) {
    g <- match(pathway, st$pathways)
    return(st$events[.edt_path_up(st, g, match(event, st$events))])
  }
  expect_identical(path("ward", "death"), c("death", "hosp", "onset"))
  expect_identical(path("home", "death"), c("death", "onset"))
  expect_identical(path("ward", "onset"), "onset")
  expect_length(.edt_path_up(st, 1L, 0L), 0L)
  expect_length(.edt_entry_path(1L, 0L, st), 0L)
})

test_that("only whole names of a family's parameters are replaced", {
  fam <- list(dpars = c("mu", "sigma"))
  expect_identical(
    .edt_with_refs("mu, exp(sigma) + mu2", fam, c("muhosp[i]", "sigmahosp")),
    "muhosp[i], exp(sigmahosp) + mu2"
  )
})

test_that("the growth prior's constant is the log of its summed weights", {
  rate <- c(-0.3, 0, 0.2)
  want <- vapply(rate, function(r) log(sum(exp(-r * 0:9))), numeric(1))
  expect_equal(.edt_root_lnorm(rate, 10), want, tolerance = 1e-12)
  # A long window at a high rate does not overflow.
  expect_equal(.edt_root_lnorm(-5, 400), 5 * 399 - log1p(-exp(-5)),
    tolerance = 1e-12
  )
})
