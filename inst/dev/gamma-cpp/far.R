# What the present Stan bodies do far in the upper tail.
library(testthat); library(primarycensored)
e <- new.env(parent = asNamespace("primarycensored"))
for (f in list.files("tests/testthat", "^(setup|helper).*R$", full.names = TRUE)) sys.source(f, e, chdir = TRUE)
x <- parse("tests/testthat/test-stan-gamma-cpp.R")
for (i in x) if (is.call(i) && identical(i[[1]], as.name("<-"))) eval(i, e)
m <- e$gamma_models()
for (k in names(m)) for (p in list(c(6, 30), c(6, 60), c(6, 200), c(6, 600), c(6, 2000), c(6, 20000), c(20, 200), c(20, 2000), c(40, 40000), c(100, 1000), c(100, 1e5))) for (w in 0:1) {
  d <- e$gamma_grid(p[1], p[2] / p[1]); d$which <- w
  r <- tryCatch({o <- e$stan_log_prob(m[[k]], d, list(theta = c(0, 0))); paste(format(c(o$lp, o$grad)), collapse = " ")}, error = function(c) paste("ERROR", substr(gsub("\n", " ", conditionMessage(c)), 1, 160)))
  cat("FAR", k, "shape", p[1], "x", p[2], "function", w, "|", r, "\n")
}
