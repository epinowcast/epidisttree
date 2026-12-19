# `brms` gives a parameter the formula fixes as one value for each draw.
test_that("a fixed parameter with a value for each draw is fixed", {
  expect_true(.edt_fixed_dpar(rep(0, 30)))
  expect_true(.edt_fixed_dpar(0))
  expect_false(.edt_fixed_dpar(matrix(0, 30, 5)))
  expect_false(.edt_fixed_dpar(structure(list(), class = "bprepl")))
})

test_that("fixed pathway probabilities are not mixed over", {
  data <- open_prep_data()
  ndraws <- 5
  prep <- mock_prep(data, open_dpars(data, ndraws, rep(-0.4, ndraws)))
  ppath <- .edt_family_info(prep)$spec$ppath
  expect_false(is.null(.edt_row_lpp(prep, 3)))
  for (dp in ppath) {
    prep$dpars[[dp]] <- rep(0, ndraws)
  }
  expect_null(.edt_row_lpp(prep, 3))
})

test_that("a fixed pmiss with a value for each draw is fixed", {
  toy <- toy_structure()
  data <- as_epidist_tree_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, quad_nodes = 5L,
    obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  prep <- mock_prep(data, toy_dpars(n = 3))
  offsets <- .edt_family_info(prep)$spec$offsets$pmiss
  expect_false(.edt_pmiss_fixed(prep, offsets))
  prep$dpars$pmiss <- rep(0.5, 3)
  expect_true(.edt_pmiss_fixed(prep, offsets))
})
