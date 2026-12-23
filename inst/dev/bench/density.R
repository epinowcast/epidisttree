# Rscript density.R PKG VERSION, then `density.R compare`. The density of each
# record integrated over its positions, for VERSION main, one or both. On main
# and one each event has two positions, each with its own nodes, so nothing is
# assumed about sharing them. The versions agree at any number of nodes, so few
# are used, and the gap from the marginal model printed here is that of so few
# nodes. The package tests compare with that model on 12.
v <- commandArgs(TRUE); dir.create("work", FALSE); W <- normalizePath("work")
if (v[1] == "compare") { r <- lapply(c(main = "main", one = "one", both = "both"), function(x) readRDS(file.path(W, paste0("dens-", x, ".rds")))); for (n in names(r$main)) { g <- function(a) max(abs(r[[a]][[n]]$latent - r$main[[n]]$latent)); m <- r$main[[n]]
    cat("RESULT density", n, "rows", length(m$latent), "| largest gap from main: one", signif(g("one"), 3), "both", signif(g("both"), 3), "| both from marginal", if (is.null(r$both[[n]]$marginal)) NA else signif(max(abs(r$both[[n]]$latent - r$both[[n]]$marginal)), 3), "\n"); stopifnot(all(is.finite(m$latent)), g("one") < 1e-8, g("both") < 1e-8) }; quit() }
setwd(v[1]); suppressMessages(library(testthat)); suppressMessages(devtools::load_all(".", quiet = TRUE)); e <- new.env(parent = asNamespace("epidisttree")); for (f in list.files("tests/testthat", "^helper", full.names = TRUE)) sys.source(f, e, chdir = TRUE)
s <- parse("tests/testthat/test-latent-lpmf.R"); for (x in s) if (is.call(x) && identical(x[[1]], as.name("<-"))) eval(x, e); e$ver <- v[2]
out <- with(e, { d0 <- as.Date("2025-01-10")
  integral <- function(fns, data, pars, q) { quad <- latent_gauss(q); E <- length(attr(data, "structure")$events); two <- ver != "both"; n <- if (two) 2 * E else E; k <- as.matrix(expand.grid(rep(list(seq_len(q)), n))); wq <- apply(k, 1, function(z) prod(quad$w[z])); data$n <- 1
    vapply(seq_len(nrow(data)), function(i) log(sum(wq * exp(vapply(seq_len(nrow(k)), function(j) { u <- matrix(quad$x[k[j, 1:E]], 1); if (two) latent_lpmf(fns, data, pars, u = u, w = matrix(quad$x[k[j, E + 1:E]], 1), at = i) else latent_lpmf(fns, data, pars, u = u, at = i) }, 0)))), 0) }
  a <- one_delay_data(as_epidist_tree_latent_model); pa <- one_delay_pars
  b <- two_pathway_data(as_epidist_tree_latent_model); pb <- list(mu = 1, sigma = 0.5, mudeath = 1.4, sigmadeath = 0.4, perror = 0.1, pmiss = 0.2, ppathdead = 0.7)
  # Three events in a chain, with dates out of order, on one day and missing.
  rows <- data.frame(onset = d0 + c(0, 0, NA, 2, 0), report = d0 + c(0, 3, 2, 1, NA), hosp = d0 + c(4, NA, 2, 4, 3))
  ch <- suppressMessages(as_epidist_tree_latent_model(rows, with_families(epidisttree_delays(c("onset", "report"), c("report", "hosp"), name = c("a", "rh")), epidisttree_family("gamma")), obs_date = d0 + 5, date_min = d0 - 3, max_delay = 12, primary = "uniform"))
  pc <- list(mu = 1, shape = 1.5, murh = 0.8, shaperh = 2, perror = 0.15, pmiss = 0.2)
  run <- function(d, p, q) integral(compile_edt_functions(d), d, stan_dpars(d, p), q)
  list(`one delay` = list(latent = run(a, pa, 5), marginal = marginal_row_ll(one_delay_data(as_epidist_tree_model), pa)), `two pathways` = list(latent = run(b, pb, 3)), `three events in a chain` = list(latent = run(ch, pc, 4))) })
saveRDS(out, file.path(W, paste0("dens-", v[2], ".rds"))); str(out)
