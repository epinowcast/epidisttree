brms_lroot_code <- function() {
  return(paste(
    "parameters {",
    "  vector[Ks_lroot] bs_lroot;  // unpenalized spline coefficients",
    "  // standardized penalized spline coefficients",
    "  vector[knots_lroot_1[1]] zs_lroot_1_1;",
    "  vector<lower=0>[nb_lroot_1] sds_lroot_1;",
    "}",
    "transformed parameters {",
    "  // penalized spline coefficients",
    "  vector[knots_lroot_1[1]] s_lroot_1_1;",
    "  real lprior = 0;",
    "  // compute penalized spline coefficients",
    "  s_lroot_1_1 = sds_lroot_1[1] * zs_lroot_1_1;",
    "}",
    "model {",
    "  target += lprior;",
    "  target += std_normal_lpdf(zs_lroot_1_1);",
    "}",
    sep = "\n"
  ))
}

test_that("the root curve's coefficients become centred parameters", {
  out <- .edt_centre_curve_code(brms_lroot_code())
  expect_match(out, "  vector[knots_lroot_1[1]] s_lroot_1_1;", fixed = TRUE)
  expect_match(
    out, "target += normal_lpdf(s_lroot_1_1 | 0, sds_lroot_1[1]);",
    fixed = TRUE
  )
  expect_no_match(out, "zs_lroot")
  expect_no_match(out, "compute penalized")
  # The coefficient is now declared once, among the parameters.
  expect_lt(
    regexpr("s_lroot_1_1;", out, fixed = TRUE),
    regexpr("transformed parameters", out, fixed = TRUE)
  )
  declared <- gregexpr("vector[knots_lroot_1[1]]", out, fixed = TRUE)
  expect_identical(lengths(regmatches(out, declared)), 1L)
})

test_that("code without a penalised root curve is returned unchanged", {
  code <- paste(
    "parameters {", "  real a;", "}", "model {",
    "  target += normal_lpdf(a | 0, 1);", "}",
    sep = "\n"
  )
  expect_identical(.edt_centre_curve_code(code), code)
})

test_that("code of a form that is not expected stops with an error", {
  code <- sub(
    "  target += std_normal_lpdf(zs_lroot_1_1);\n", "",
    brms_lroot_code(),
    fixed = TRUE
  )
  expect_error(.edt_centre_curve_code(code), "Cannot centre")
})
