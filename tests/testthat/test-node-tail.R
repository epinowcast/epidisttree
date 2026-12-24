# Delays much longer than usual, for events whose time within the day is
# integrated over nodes.

test_that("the delay probabilities between nodes keep a far upper tail", {
  nodes <- .edt_node_weights(5L)
  half <- nodes$glw / 8
  days <- 60L
  sigma <- 0.2
  families <- list(
    lognormal = list(
      dpars = list(mu = log(4) - sigma^2 / 2, sigma = sigma),
      upper = function(x) {
        return(stats::plnorm(
          x, log(4) - sigma^2 / 2, sigma,
          lower.tail = FALSE
        ))
      }
    ),
    gamma = list(
      dpars = list(mu = 4, shape = 8),
      upper = function(x) stats::pgamma(x, 8, 2, lower.tail = FALSE)
    )
  )
  # The time of a parent that is not at a node is uniform over its day.
  day <- latent_gauss(40)
  lags <- c(5, 21, 41)
  for (name in names(families)) {
    fam <- families[[name]]
    for (parent in c(TRUE, FALSE)) {
      for (child in c(TRUE, FALSE)) {
        if (!parent && !child) next
        kern <- .edt_qkernel(name, fam$dpars, days, nodes, parent, child)
        # Parent node 2 and child node 4, where there are nodes.
        found <- kern[1, lags, if (parent) 2 else 1, if (child) 4 else 1]
        from <- if (parent) nodes$u[2] else day$x
        weight <- if (parent) 1 else day$w
        ends <- if (child) nodes$u[4] + c(-1, 1) * half[4] else 0:1
        exact <- vapply(lags - 1, function(lag) {
          return(sum(weight * (
            fam$upper(lag + ends[1] - from) - fam$upper(lag + ends[2] - from)
          )))
        }, numeric(1))
        exact <- exact * if (child) 4 else 1
        # The kernel is divided by a sum that differs from 1 by the error of
        # the nodes, so lags are compared with the first.
        expect_equal(
          log(found / found[1]), log(exact / exact[1]),
          tolerance = 1e-7,
          label = sprintf("%s, parent %s, child %s", name, parent, child)
        )
      }
    }
  }
})

test_that("a very long pending delay has dates drawn with nodes", {
  day <- as.Date("2025-01-10")
  sigma <- 0.2
  data <- suppressMessages(as_epidist_tree_model(
    data.frame(a = day, b = as.Date(NA), c = as.Date(NA)),
    with_families(
      epidisttree_delays(c("a", "b"), c("b", "c")),
      epidisttree_family("lognormal")
    ),
    obs_date = day + 38, date_min = day, max_delay = 60, primary = "uniform",
    quad_nodes = 5
  ))
  dpars <- .edt_dpar_spec(data)$dpars
  pars <- list(perror = rep(0, 50), pmiss = rep(0, 50))
  pars[grep("^mu", dpars, value = TRUE)] <- list(
    rep(log(4) - sigma^2 / 2, 50)
  )
  pars[grep("^sigma", dpars, value = TRUE)] <- list(rep(sigma, 50))
  prep <- mock_prep(data, pars)
  paths <- .edt_node_pathways(.edt_prep_row(1L, prep), prep, sides = 0L)
  row <- paths$rows[[paths$set]]
  withr::local_seed(1)
  true <- .edt_sample(row, .edt_messages(row))$true
  expect_false(anyNA(true))
  expect_true(all(true[, 2] > 38))
})
