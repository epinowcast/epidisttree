test_that("the Stan test helpers read the model data without warnings", {
  toy <- toy_structure()
  for (entry in list(NULL, "hosp")) {
    data <- as_epidist_tree_model(
      toy_linelist(), toy$delays,
      max_delay = 6L, entry = entry,
      obs_date = as.Date("2025-01-10"), primary = "uniform"
    )
    expect_no_warning(data_dates(data))
    expect_identical(suppressWarnings(data_dates(data)), .edt_model_dates(data))
    expect_no_warning(edt_lpmf_args(data, toy_dpars(n = 1)))
    # Without `entry`, the entry event stays the one the data give
    args <- suppressWarnings(edt_lpmf_args(data, toy_dpars(n = 1)))
    expect_identical(
      args$entry_reach,
      c(
        .edt_entry_index(attr(data, "entry"), attr(data, "structure")),
        .edt_error_reach_of(data), .edt_block_size(data)
      )
    )
  }
})
