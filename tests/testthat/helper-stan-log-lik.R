# The Stan program for `log_lik()` compiles for each model, so only the tests
# of the program itself turn it on, with `local_options()`.
options(epidisttree.stan_log_lik = FALSE)
