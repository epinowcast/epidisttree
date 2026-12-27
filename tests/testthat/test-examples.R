# The examples that need a fit only run in an interactive session. Here they
# run with made-up draws in place of a fit, so nothing is compiled or sampled.

test_that("the examples that need a fit run", {
  skip_on_cran()
  skip_if_not_installed("dplyr")
  skip_if_not_installed("ggdist")
  skip_if_not_installed("ggplot2")
  # A checkout has the help pages in `man`, and R CMD check has them installed.
  root <- testthat::test_path("..", "..")
  pages <- if (dir.exists(file.path(root, "man"))) {
    tools::Rd_db(dir = root)
  } else {
    tools::Rd_db("epidisttree")
  }
  skip_if(length(pages) == 0, "No help pages are installed")
  original <- epidist::epidist
  # Most examples simulate the same people, so they share a fit.
  fits <- new.env()
  local_mocked_bindings(
    epidist = function(data, formula, family, ...) {
      key <- rlang::hash(list(as.list(data), deparse1(formula), family$family))
      if (is.null(fits[[key]])) {
        fit <- original(data, formula = formula, family = family, empty = TRUE)
        fits[[key]] <- add_made_up_draws(fit, 1, 20L)
      }
      return(fits[[key]])
    },
    .package = "epidist"
  )
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  withr::local_pdf(NULL)
  found <- character(0)
  for (page in names(pages)) {
    code <- utils::capture.output(tools::Rd2ex(pages[[page]]))
    if (!any(grepl("if (interactive()", code, fixed = TRUE))) next
    found <- c(found, page)
    calls <- parse(text = code)
    block <- Filter(function(x) identical(x[[1]], quote(`if`)), calls)[[1]]
    # Each fold is a fit of its own.
    steps <- Filter(function(x) {
      return(!any(c("kfold", "reloo") %in% all.names(x)))
    }, as.list(block[[3]][[2]])[-1])
    env <- new.env(parent = globalenv())
    withr::local_seed(1)
    expect_no_error(suppressWarnings(suppressMessages(
      for (step in steps) {
        shown <- withVisible(eval(step, env))
        if (shown$visible) utils::capture.output(print(shown$value))
      }
    )))
  }
  expect_length(found, 14)
})
