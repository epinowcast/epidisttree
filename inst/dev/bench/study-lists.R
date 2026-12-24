# The line list of a setting, made once by the present code for every version.
library(epidisttree); source("inst/dev/chronofix-comparison/design.R"); s <- commandArgs(TRUE)
saveRDS(simulate_run(filter(runs, setting == s, size == 300, rep == 1))$observed, paste0("list-", s, ".rds"))
