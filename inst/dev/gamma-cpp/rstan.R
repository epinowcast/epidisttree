# The two gamma functions in rstan, with the Stan bodies alone and with the
# header as well, as a package built with rstan has them.
library(rstan); library(primarycensored)
code <- function(name, cpp = FALSE) paste(
  "functions {", pcd_load_stan_functions(c("gamma_lcdf_logx", "gamma_lcdf_lccdf_logx"), dependencies = TRUE, cpp = cpp), "}",
  "data { int N; vector[N] lx; vector[N] a; int kind; int which; }",
  "parameters { vector[N] u; vector[N] v; }",
  "model { for (i in 1:N) {",
  "  real x = lx[i] + u[i]; real s = a[i] * exp(v[i]);",
  "  if (which == 0) target += kind == 0 ? gamma_lcdf_logx(x, s) : kind == 1 ? gamma_lcdf_logx(lx[i], s) : gamma_lcdf_logx(x, a[i]);",
  "  else target += kind == 0 ? gamma_lcdf_lccdf_logx(x, s)[which] : kind == 1 ? gamma_lcdf_lccdf_logx(lx[i], s)[which] : gamma_lcdf_lccdf_logx(x, a[i])[which];",
  "} }", paste("//", name), sep = "\n")
build <- function(name, header, cpp = FALSE) {
  args <- if (header) pcd_stan_compile_args(code(name, cpp), "rstan") else list(stan_model_args = list(), env = character(0))
  if (header) print(args)
  withr::with_envvar(args$env, do.call(stan_model, c(list(model_code = code(name, cpp), model_name = name), args$stan_model_args)))
}
# The third has no Stan bodies, so it only links if the header gives them.
m <- list(bodies = build("bodies", FALSE), header = build("header", TRUE), declared = build("declared", TRUE, TRUE))
g <- expand.grid(ratio = c(1e-6, .01, .3, .49, .51, .9, 1.1, 1.5, 2), a = c(.1, .5, 1, 2, 4, 10, 64)); n <- nrow(g)
for (kind in 0:2) for (which in 0:2) {
  d <- list(N = n, lx = log(g$a * g$ratio), a = g$a, kind = kind, which = which)
  f <- lapply(m, function(z) suppressWarnings(sampling(z, d, chains = 0)))
  l <- lapply(f, grad_log_prob, numeric(2 * n)); v <- vapply(l, attr, 1, "log_prob")
  for (k in c("header", "declared")) cat("RSTAN", k, "data", c("none", "x", "shape")[kind + 1], "output", which, "value gap", signif(abs(v[[k]] - v[["bodies"]]), 2),
    "largest gradient gap", signif(max(abs(l[[k]] - l$bodies) / pmax(abs(l$bodies), 1)), 2), "identical to bodies", identical(as.vector(l[[k]]), as.vector(l$bodies)), "finite", all(is.finite(unlist(l))), "\n")
}
