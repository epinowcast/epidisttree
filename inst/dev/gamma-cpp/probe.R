# Values and gradients of the two gamma functions, by header, at a grid.
library(cmdstanr)
code <- paste(
  "functions {", primarycensored::pcd_load_stan_functions("gamma_lcdf_lccdf_logx", dependencies = TRUE, cpp = FALSE), "}",
  "data { int mode; }", "parameters { real lx; real a; }",
  "model { target += mode == 1 ? gamma_lcdf_logx(lx, a) : gamma_lcdf_lccdf_logx(lx, a)[2]; }", sep = "\n")
g <- expand.grid(ratio = c(1e-6, .01, .1, .3, .49, .51, .7, .9, 1, 1.1, 1.5, 2, 4, 10, 30), a = c(.01, .1, .5, 1, 2, 4, 10, 64, 100, 300, 500))
g <- g[g$a * g$ratio <= 700, ]; g$lx <- log(g$a * g$ratio)
writeLines(jsonlite::toJSON(list(params_r = unname(as.matrix(g[, c("lx", "a")]))), digits = NA), "p.json")
for (h in c("base", "both")) {
  dir.create(paste0("p-", h)); mod <- cmdstan_model(write_stan_file(code, dir = paste0("p-", h)), user_header = file.path(getwd(), "h", h, "primarycensored.hpp"))
  for (k in 1:2) {
    write_stan_json(list(mode = k), "d.json"); f <- sprintf("probe-%s-%d.csv", h, k)
    system2(mod$exe_file(), c("log_prob", "unconstrained_params=p.json", "data", "file=d.json", "output", paste0("file=", f), "sig_figs=17"), stdout = FALSE)
    stopifnot(length(grep("^#|^lp", readLines(f), invert = TRUE)) == nrow(g))
  }
}
