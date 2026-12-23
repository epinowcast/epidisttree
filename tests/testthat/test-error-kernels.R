test_that("each error kernel falls to 1% of its peak at its reach", {
  for (kernel in .edt_error_kernels()) {
    size <- c(1, 4)
    weight <- exp(kernel$log_weight(size, c(0, kernel$reach * size)))
    expect_identical(weight[, 1], c(1, 1))
    expect_equal(
      c(weight[1, 2], weight[2, 3]), c(0.01, 0.01),
      tolerance = 1e-12
    )
  }
})

test_that("a kernel's scale is found whatever the order of the families", {
  expect_identical(
    .edt_error_dpars(c("normal", "uniform", "laplace"))$size,
    c("errorsd", NA, "errorscale")
  )
  expect_length(.edt_kernel_sizes("uniform"), 0L)
})
