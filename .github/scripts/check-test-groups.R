# Every test file must run in exactly one group of check-cmdstan.yaml.
# A file in none is a hole and a file in two runs twice, which is how
# the exclusions of the `rest` group drift from the listed groups.
lines <- readLines(file.path(".github", "workflows", "check-cmdstan.yaml"))
groups <- sub("^ *- group: ", "", grep("^ *- group: ", lines, value = TRUE))
filters <- sub(
  "^ *filter: '(.*)'$", "\\1", grep("^ *filter: '", lines, value = TRUE)
)
stopifnot(length(groups) == length(filters))
files <- list.files(file.path("tests", "testthat"), "^test-.*\\.R$")
files <- sub("^test-(.*)\\.R$", "\\1", files)
hits <- vapply(files, function(f) {
  return(sum(vapply(filters, grepl, logical(1), x = f, perl = TRUE)))
}, integer(1))
for (f in files[hits != 1L]) {
  cat("Test file", f, "is in", hits[[f]], "groups.\n")
}
empty <- groups[vapply(filters, function(p) {
  return(!any(grepl(p, files, perl = TRUE)))
}, logical(1))]
for (g in empty) {
  cat("Group", g, "matches no test file.\n")
}
if (any(hits != 1L) || length(empty) > 0L) {
  quit(status = 1L)
}
cat("Every one of", length(files), "test files is in exactly one group.\n")
