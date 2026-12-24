library(cmdstanr); library(primarycensored)
z <- read.csv("../inst/dev/gamma-cpp/tilt.csv")
code <- "data { real rate; real a; int k; }
parameters { real th; }
model {
  real s = a * exp(th);
  if (k <= 2) target += primarycensored_tilt_pair(5, 2, 0.1, {s, rate})[k];
  else if (k <= 4) target += primarycensored_tilt_pair(5, 5, 0.1, {1.0, 1 / rate, s})[k - 2];
  else target += primarycensored_lcdf(5 | k == 5 ? 2 : 5, k == 5 ? {s, rate} : {1.0, 1 / rate, s}, 1, 0, positive_infinity(), 2, {0.1});
}"
m <- lapply(c(stan = FALSE, cpp = TRUE), function(cpp) {
  d <- tempfile(); dir.create(d)
  f <- write_stan_file(paste(pcd_load_stan_functions(wrap_in_block = TRUE, cpp = cpp), code, sep = "\n"), dir = d)
  if (cpp) cmdstan_model(f, user_header = pcd_stan_header()) else cmdstan_model(f)
})
write_stan_json(list(th = 0), "p.json")
what <- c("gamma lower", "gamma upper", "gengamma lower", "gengamma upper", "gamma lcdf", "gengamma lcdf")
for (i in seq_len(nrow(z))) for (k in 1:6) for (w in names(m)) {
  write_stan_json(list(rate = z$rate[i], a = z$a[i], k = k), "d.json"); unlink("o.csv")
  st <- suppressWarnings(system(paste("ulimit -v 8000000; timeout 60", m[[w]]$exe_file(), "log_prob constrained_params=p.json data file=d.json output file=o.csv sig_figs=17 > log.txt 2>&1")))
  l <- if (file.exists("o.csv")) grep("^#|^lp", readLines("o.csv"), invert = TRUE, value = TRUE)
  r <- if (st == 0 && length(l)) {
    v <- as.numeric(strsplit(l[1], ",")[[1]])
    if (k > 4) paste("got", paste(signif(v, 5), collapse = " ")) else {
      e <- if (k %% 2) c(z$lt[i], z$lt_a[i]) else c(z$lu[i], z$lu_a[i])
      paste("gap value", signif(abs(v[1] / e[1] - 1), 2), "shape", signif(abs(v[2] / (e[2] * z$a[i]) - 1), 2))
    }
  } else paste("STOPPED", st, substr(paste(grep("xception|rror|alloc", readLines("log.txt"), value = TRUE), collapse = " "), 1, 170))
  cat("TILT", w, what[k], z$a[i], "z", z$z[i], "|", r, "\n")
}
