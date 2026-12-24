# Time, memory and accuracy of the two gamma functions at huge shapes, with the
# Stan bodies and with the C++ versions, for each evaluation on its own.
library(cmdstanr)
z <- read.csv("../inst/dev/gamma-cpp/huge.csv", colClasses = c(at = "character"))
code <- paste("data { real lx; real a; int f; int k; }", "parameters { vector[2] th; }", "model {",
  "  if (f == 0) target += gamma_lcdf_logx(lx + th[1], a * exp(th[2]));", "  else target += gamma_lcdf_lccdf_logx(lx + th[1], a * exp(th[2]))[k];", "}", sep = "\n")
h <- normalizePath(primarycensored::pcd_stan_header())
m <- lapply(c(stan = FALSE, cpp = TRUE), function(cpp) {
  d <- tempfile(); dir.create(d)
  f <- write_stan_file(paste(primarycensored::pcd_load_stan_functions(wrap_in_block = TRUE, cpp = cpp), code, sep = "\n"), dir = d)
  if (cpp) cmdstan_model(f, user_header = h) else cmdstan_model(f)
})
write_stan_json(list(th = c(0, 0)), "p.json")
gap <- function(u, v) if (abs(v) < 1e-300) abs(u) else abs(u / v - 1)
for (i in seq_len(nrow(z))) for (f in 0:2) for (w in names(m)) {
  write_stan_json(list(lx = z$log_x[i], a = z$a[i], f = min(f, 1), k = max(f, 1)), "d.json"); unlink(c("o.csv", "t.txt"))
  st <- suppressWarnings(system(paste("ulimit -v 8000000; /usr/bin/time -o t.txt -f '%e %M' timeout 60", m[[w]]$exe_file(), "log_prob constrained_params=p.json data file=d.json output file=o.csv sig_figs=17 > log.txt 2>&1")))
  tm <- tail(readLines("t.txt"), 1); l <- if (file.exists("o.csv")) grep("^#|^lp", readLines("o.csv"), invert = TRUE, value = TRUE)
  ref <- unlist(z[i, if (f == 2) c("lq", "lq_x", "lq_a") else c("lp", "lp_x", "lp_a")]) * c(1, 1, z$a[i])
  r <- if (st == 0 && length(l)) {v <- as.numeric(strsplit(l[1], ",")[[1]]); paste("gaps", paste(signif(mapply(gap, v, ref), 2), collapse = " "), "| got", paste(signif(v, 4), collapse = " "))} else paste("STOPPED", st, substr(paste(grep("xception|rror|alloc", readLines("log.txt"), value = TRUE), collapse = " "), 1, 120))
  cat("HUGE", w, c("lcdf", "both[1]", "both[2]")[f + 1], z$a[i], z$at[i], "| s kB", tm, "|", r, "\n")
}
