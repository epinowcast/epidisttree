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

smooth_code <- function(smooth) {
  set.seed(1)
  d <- data.frame(
    y = rnorm(100), x = runif(100), z = runif(100),
    g = factor(rep(c("a", "b"), 50))
  )
  frm <- brms::bf(as.formula("y ~ 1"), as.formula(paste("sigma ~", smooth)))
  return(brms::make_stancode(frm, data = d, family = stats::gaussian()))
}

smooths <- c(
  s = "s(x, k = 3)",
  `s with a basis` = "s(x, bs = 'cr', k = 4)",
  t2 = "t2(x, z, k = 5)",
  by = "s(x, by = g, k = 3)",
  `several smooths` = "s(x, k = 3) + s(z, k = 3)",
  `smooth and fixed effect` = "g + s(x, k = 3)"
)

test_that("every smooth form of brms is centred and still compiles shape", {
  skip_if_not_installed("brms")
  for (name in names(smooths)) {
    code <- smooth_code(smooths[[name]])
    out <- .edt_centre_curve_code(code, dpar = "sigma")
    expect_no_match(out, "zs_sigma", info = name)
    expect_no_match(out, "sds_sigma_\\d+\\[\\d+\\] \\* ", info = name)
    # One centred prior per coefficient vector that was non-centred.
    n_before <- lengths(regmatches(
      code, gregexpr("std_normal_lpdf(zs_sigma", code, fixed = TRUE)
    ))
    n_after <- lengths(regmatches(
      out, gregexpr("normal_lpdf\\(s_sigma_\\d+_\\d+ \\| 0, sds", out)
    ))
    expect_gt(n_before, 0L)
    expect_identical(n_after, n_before, info = name)
    # Each coefficient is declared once, as a parameter.
    for (s in unique(regmatches(
      out, gregexpr("s_sigma_\\d+_\\d+", out)
    )[[1]])) {
      decl <- gregexpr(sprintf("vector\\[[^]]*\\]*\\] %s;", s), out)[[1]]
      expect_length(decl, 1L)
      expect_lt(decl[1], regexpr("transformed parameters", out, fixed = TRUE))
    }
  }
})

test_that("brms code with changed smooth lines stops with an error", {
  skip_if_not_installed("brms")
  for (name in names(smooths)) {
    code <- smooth_code(smooths[[name]])
    changed <- sub(
      paste0(
        "(s_sigma_\\d+_\\d+) = (sds_sigma_\\d+\\[\\d+\\]) \\* ",
        "(zs_sigma_\\d+_\\d+);"
      ),
      "\\1 = \\3 * \\2;", code
    )
    expect_error(
      .edt_centre_curve_code(changed, dpar = "sigma"), "Cannot centre",
      info = name
    )
  }
})
