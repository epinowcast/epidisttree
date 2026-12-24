# The shape gradient of primarycensored_uniform_lcdf() for a gamma delay, and
# for the generalised gamma that is the same gamma, and the memory of the
# continued fraction in gamma_lcdf_lccdf_logx() where it takes most steps.
library(cmdstanr); library(primarycensored)
z <- read.csv("../inst/dev/gamma-cpp/marg.csv")
code <- "data { real rate; real a; int id; int gg; real lx; }
parameters { vector[2] th; }
model {
  if (gg == 2) target += gamma_lcdf_lccdf_logx(lx + th[1], a * exp(th[2]))[2];
  else if (gg == 1) target += primarycensored_uniform_lcdf(5 | id, {1.0, exp(-th[2]) / rate, a * exp(th[1])}, 1);
  else target += primarycensored_uniform_lcdf(5 | id, {a * exp(th[1]), rate * exp(th[2])}, 1);
}"
m <- lapply(c(stan = FALSE, cpp = TRUE), function(cpp) {
  d <- tempfile(); dir.create(d)
  f <- write_stan_file(paste(pcd_load_stan_functions(wrap_in_block = TRUE, cpp = cpp), code, sep = "\n"), dir = d)
  if (cpp) cmdstan_model(f, user_header = pcd_stan_header()) else cmdstan_model(f)
})
write_stan_json(list(th = c(0, 0)), "p.json")
at <- function(w, d) {
  write_stan_json(d, "d.json"); unlink(c("o.csv", "t.txt"))
  st <- suppressWarnings(system(paste("ulimit -v 8000000; /usr/bin/time -o t.txt -f '%e s %M kB' timeout 120", m[[w]]$exe_file(), "log_prob constrained_params=p.json data file=d.json output file=o.csv sig_figs=17 > log.txt 2>&1")))
  l <- if (file.exists("o.csv")) grep("^#|^lp", readLines("o.csv"), invert = TRUE, value = TRUE)
  list(use = tail(readLines("t.txt"), 1), v = if (st == 0 && length(l)) as.numeric(strsplit(l[1], ",")[[1]]),
    why = paste("STOPPED", st, substr(paste(grep("xception|rror|alloc", readLines("log.txt"), value = TRUE), collapse = " "), 1, 110)))
}
for (i in integer(0)) for (g in 0:1) for (w in names(m)) {
  r <- at(w, list(rate = z$rate[i], a = z$a[i], id = pcd_stan_dist_id(c("gamma", "gengamma")[g + 1], "delay"), gg = g, lx = 0))
  ref <- c(z$lp[i], z$by_a[i] * z$a[i], z$by_rate[i] * z$rate[i])
  cat("MARG", c("gamma", "gengamma")[g + 1], w, z$a[i], "z", z$z[i], "|", if (is.null(r$v)) r$why else c("gap value", signif(abs(r$v / ref - 1), 2)[1], "shape", signif(abs(r$v / ref - 1), 2)[2], "rate", signif(abs(r$v / ref - 1), 2)[3]), "|", r$use, "\n")
}
for (a in 10^c(8, 10, 12, 14, 16, 18)) for (up in 0:4) {
  lx <- log(a + 1); while (exp(lx) < a + 1) lx <- lx + 2^-52 * lx
  lx <- lx + up * 2^-52 * lx
  r <- at("stan", list(rate = 1, a = a, id = 1, gg = 2, lx = lx))
  cat("WORST stan", a, "ulp", up, "|", r$use, "|", if (is.null(r$v)) r$why else signif(r$v, 4), "\n")
}
