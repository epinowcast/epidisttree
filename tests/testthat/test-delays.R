test_that("epidisttree_delays() names the delays and builds a tree", {
  d <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("rep", "hosp", "death")
  )
  expect_s3_class(d, "epidisttree_delays")
  expect_named(d, c("from", "to", "name", "pathway"))
  expect_identical(d$name, c("onsetrep", "onsethosp", "hospdeath"))
  st <- .edt_delay_structure(d)
  expect_identical(st$events, c("onset", "hosp", "rep", "death"))
  expect_identical(st$order[1, 1], 1L)
  expect_identical(st$depth, 2L)
})

test_that("epidisttree_delays() rejects structures that are not trees", {
  expect_error(
    epidisttree_delays(c("a", "b"), c("c", "c")),
    "more than one parent"
  )
  expect_error(
    epidisttree_delays(c("a", "b"), c("b", "a")),
    "exactly one root"
  )
  expect_error(
    epidisttree_delays(c("a", "a"), c("b", "c"), name = c("x", "y1")),
    "lower case"
  )
})

test_that("pathways get their own structure", {
  d <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death"),
    pathway = list(c("comm", "hosp"), "hosp", "hosp")
  )
  st <- .edt_delay_structure(d)
  expect_identical(st$pathways, c("comm", "hosp"))
  expect_identical(st$active[1, ], c(1L, 0L, 1L, 0L))
  expect_identical(st$depth, c(1L, 2L))
})

test_that(".edt_dpar_spec() gives each delay suffixed parameters", {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  d <- as_epidist_tree_model(
    ll, toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = 10, primary = "uniform"
  )
  spec <- .edt_dpar_spec(d)
  expect_identical(
    spec$dpars,
    c(
      "mu", "sigma", "muoh", "shapeoh", "muhd", "shapehd", "perror",
      "pmiss", "perroronset", "perrorhosp", "perrorreport", "perrordeath",
      "pmissonset", "pmisshosp", "pmissreport", "pmissdeath"
    )
  )
  d2 <- as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 10, primary = "expgrowth"
  )
  spec2 <- .edt_dpar_spec(d2)
  expect_true("pmissonset" %in% spec2$dpars)
  expect_true("pgrowth" %in% spec2$dpars)
})

test_that("delay families come from epidist", {
  skip_if_not_installed("flexsurv")
  d <- with_families(
    epidisttree_delays(c("onset", "onset"), c("report", "hosp")),
    epidisttree_family(brms::exponential(), onsethosp = epidist::gengamma())
  )
  expect_identical(d$dist, c("exponential", "gengamma"))
  expect_identical(
    unlist(.edt_delay_dpars(d)),
    c("mu", "muonsethosp", "sigmaonsethosp", "Qonsethosp")
  )
  pr <- .edt_delay_priors(d)
  expect_true(all(c("", "muonsethosp", "sigmaonsethosp", "Qonsethosp") %in%
    pr$dpar))
  expect_error(epidisttree_family("nope"), "not a supported family")
  expect_error(
    epidisttree_family(brms::lognormal(), ab = "nope"), "not a supported family"
  )
})

test_that("family names are resolved by epidist", {
  skip_if_not_installed("flexsurv")
  d <- with_families(
    epidisttree_delays(
      c("onset", "onset", "onset"), c("report", "hosp", "death")
    ),
    epidisttree_family(
      "gamma",
      onsethosp = "gengamma", onsetdeath = "exponential"
    )
  )
  expect_identical(d$dist, c("gamma", "gengamma", "exponential"))
  expect_identical(d$family[[1]]$link, "log")
  expect_identical(
    d$family[[2]]$param, epidist::epidist_family(NULL, "gengamma")$param
  )
})

test_that("a brms family from epidist keeps the link of every parameter", {
  f <- .edt_brmsfamily(
    epidist::epidist_family(NULL, stats::Gamma(link = "log"))
  )
  expect_identical(f$link, "log")
  # One link for each parameter other than mu, all on the log scale.
  expect_identical(f$other_links, rep("log", length(f$dpars) - 1))
})

test_that("stats families and family functions keep every link", {
  links <- function(d) {
    return(lapply(d$family, function(f) c(f$link, f$other_links)))
  }
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  ref <- with_families(delays, epidisttree_family(
    brms::brmsfamily("gamma", link = "log"),
    onsethosp = brms::lognormal()
  ))
  d <- with_families(
    delays, epidisttree_family(Gamma(link = "log"), onsethosp = brms::lognormal)
  )
  expect_identical(d$dist, c("gamma", "lognormal"))
  expect_identical(links(d), links(ref))
  expect_identical(links(d), list(c("log", "log"), c("identity", "log")))
})

test_that("epidisttree_family() holds the extras for every family form", {
  forms <- list(
    "gengamma", "gamma", Gamma(link = "log"), brms::lognormal,
    epidist::gengamma()
  )
  for (f in forms) {
    fam <- expect_no_warning(epidisttree_family(f, error = "normal"))
    expect_type(fam, "list")
    expect_identical(fam$error, "normal")
    expect_identical(fam$delay_families, list())
  }
  fam <- epidisttree_family("gengamma")
  expect_s3_class(fam, "family")
  expect_identical(fam$name, "gengamma")
})

test_that("as_epidisttree_delays() shares delays across chronofix groups", {
  delay_map <- data.frame(
    from = c("onset", "onset", "onset", "hosp"),
    to = c("report", "report", "hosp", "death"),
    group = c("community", "hospital", "hospital", "hospital"),
    distribution = c("gamma", "gamma", "log-normal", "gamma"),
    stringsAsFactors = FALSE
  )
  d <- as_epidisttree_delays(delay_map)
  expect_identical(nrow(d), 3L)
  expect_identical(d$pathway[[1]], c("community", "hospital"))
  expect_named(d, c("from", "to", "name", "pathway"))
})

family_data <- function() {
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death")
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date("2025-01-04"), death = as.Date(NA)
  )
  return(as_epidist_tree_model(
    ll, delays,
    obs_date = as.Date("2025-01-10"), max_delay = 10, primary = "uniform"
  ))
}

test_that("a single epidist() family is shared by every delay", {
  fam <- epidist::epidist_family(family_data(), Gamma(link = "log"))
  delays <- fam$epidisttree$delays
  expect_identical(delays$dist, rep("gamma", 3))
  expect_identical(
    lapply(delays$family, function(f) c(f$link, f$other_links)),
    rep(list(c("log", "log")), 3)
  )
  expect_identical(
    fam$dpars[1:6],
    c(
      "mu", "shape", "muonsethosp", "shapeonsethosp", "muhospdeath",
      "shapehospdeath"
    )
  )
})

test_that("epidisttree_family() overrides delay families by name", {
  f <- epidisttree_family(Gamma(link = "log"), hospdeath = brms::weibull())
  expect_s3_class(f, "brmsfamily")
  expect_identical(f$family, "gamma")
  expect_identical(f$link, "log")
  expect_named(f$delay_families, "hospdeath")
  fam <- epidist::epidist_family(family_data(), f)
  expect_identical(
    fam$epidisttree$delays$dist, c("gamma", "gamma", "weibull")
  )
  expect_true(all(c("shape", "shapehospdeath") %in% fam$dpars))
  expect_identical(epidisttree_family()$family, "lognormal")
})

test_that("epidisttree_family() checks the delays it names", {
  expect_error(
    epidisttree_family(brms::lognormal(), brms::weibull()), "named"
  )
  twice <- stats::setNames(list("gamma", "weibull"), c("a", "a"))
  expect_error(
    do.call(epidisttree_family, c(list(brms::lognormal()), twice)),
    "unique"
  )
  data <- family_data()
  expect_error(
    epidist::epidist_family(
      data, epidisttree_family(brms::lognormal(), onsetreport = "gamma")
    ),
    "first delay"
  )
  expect_error(
    epidist::epidist_family(
      data, epidisttree_family(brms::lognormal(), nope = "gamma")
    ),
    "nope"
  )
})

test_that("gengamma delays give the primarycensored pmf", {
  skip_if_not_installed("flexsurv")
  mu <- 1.2
  sigma <- 0.6
  Q <- 0.8
  D <- 12L
  pmf <- .edt_pmf("gengamma", list(mu, sigma, Q), D)
  ref <- primarycensored::dpcens(
    0:(D - 1), flexsurv::pgengamma,
    pwindow = 1, swindow = 1, L = 0, D = D,
    mu = mu, sigma = sigma, Q = Q
  )
  expect_equal(as.numeric(pmf), ref, tolerance = 1e-6)
})

test_that("the mean and sd give back the brms parameters", {
  # The inverse gives back the mean and sd
  moments <- list(
    lognormal = function(a) {
      m <- exp(a$meanlog + a$sdlog^2 / 2)
      return(c(m, m * sqrt(exp(a$sdlog^2) - 1)))
    },
    gamma = function(a) {
      return(c(a$shape / a$rate, sqrt(a$shape) / a$rate))
    },
    weibull = function(a) {
      g1 <- gamma(1 + 1 / a$shape)
      return(a$scale * c(g1, sqrt(gamma(1 + 2 / a$shape) - g1^2)))
    }
  )
  for (family in names(moments)) {
    delay_dist <- epidist::epidist_family_dist(family)
    args <- delay_dist$args(.edt_from_moments(family, 6, 3))
    expect_equal(moments[[family]](args), c(6, 3), tolerance = 1e-4)
  }
  expect_identical(.edt_from_moments("exponential", 6, 6), list(mu = 6))
  expect_null(.edt_from_moments("gengamma", 6, 3))
})

test_that("a delay family must cover all positive times", {
  refused <- expect_error(.edt_family("beta"), "all positive")
  expect_error(.edt_family(brms::brmsfamily("beta")), "all positive")
  # Positive, but without a Stan function in primarycensored.
  expect_error(.edt_family("frechet"), "primarycensored")
  # The error names the families that work.
  works <- .edt_supported_families()
  expect_in(
    c("lognormal", "gamma", "weibull", "exponential", "gengamma"), works
  )
  for (family in works) {
    expect_match(conditionMessage(refused), family, fixed = TRUE)
    expect_true(.edt_positive_family(.edt_family(family)))
  }
})

test_that("the first delay's name follows the same rule as the others", {
  expect_error(
    epidisttree_delays("onset", "report", name = "Onset 1"), "lower case"
  )
  expect_error(
    epidisttree_delays(
      c("onset", "onset"), c("report", "hosp"),
      name = c("", "hosp")
    ),
    "lower case"
  )
})
