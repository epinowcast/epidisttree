# One third of primarycensored's test files: the slowest file, the other files
# that compile Stan models, and the rest. Arguments: "pcd suite <part>".
part <- as.integer(tail(commandArgs(TRUE), 1))
f <- sub("^test-(.*)\\.R$", "\\1", list.files("tests/testthat", "^test-.*\\.R$"))
group <- ifelse(f == "stan-lcdf-cpp", 1L, ifelse(grepl("stan", f), 2L, 3L))
stopifnot(part %in% 1:3, length(f) > 60)
run <- f[group == part]
r <- as.data.frame(testthat::test_dir("tests/testthat", filter = paste0("^(", paste(run, collapse = "|"), ")$"),
  package = "primarycensored", load_package = "installed", reporter = "check", stop_on_failure = FALSE))
ran <- unique(sub("^test-(.*)\\.R$", "\\1", r$file))
cat("FILES part", part, "asked", length(run), "of", length(f), "ran", length(ran), "| not seen:", setdiff(run, ran), "| not asked:", setdiff(ran, run), "\n")
cat("SKIPPED", unique(paste(r$file, r$test)[r$skipped]), sep = "\n  ")
cat("\nTOTAL failed", sum(r$failed), "errors", sum(r$error), "skipped", sum(r$skipped), "passed", sum(r$passed), "\n")
if (sum(r$failed) + sum(r$error) > 0) quit(status = 1)
