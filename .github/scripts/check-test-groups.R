# Every test file that uses CmdStan must run in exactly one group of
# check-cmdstan.yaml. The jobs without CmdStan skip its tests, so a file in no
# group would never run them, and a file in two runs twice. The same holds for
# a file that reads the source tree, through `has_source`, as R-CMD-check runs
# the tests outside it. R-CMD-check runs the other files, which need no group.
lines <- readLines(file.path(".github", "workflows", "check-cmdstan.yaml"))
groups <- sub("^ *- group: ", "", grep("^ *- group: ", lines, value = TRUE))
filters <- sub(
  "^ *filter: '(.*)'$", "\\1", grep("^ *filter: '", lines, value = TRUE)
)
stopifnot(length(groups) == length(filters))
tests <- file.path("tests", "testthat")

# The names and strings in code, without its comments.
words <- function(code) {
  tokens <- utils::getParseData(parse(text = code, keep.source = TRUE))
  return(unique(
    tokens$text[tokens$terminal & tokens$token != "COMMENT"]
  ))
}
uses <- function(x, helpers) {
  return(
    any(grepl("cmdstan|^has_source$", x, ignore.case = TRUE)) ||
      any(x %in% helpers)
  )
}

# The helpers that use CmdStan, themselves or through another helper. Their
# names need not say so.
bodies <- list()
for (path in list.files(tests, "^helper.*\\.R$", full.names = TRUE)) {
  for (expr in as.list(parse(path, keep.source = FALSE))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.name(expr[[2]])) {
      bodies[[as.character(expr[[2]])]] <- words(deparse(expr[[3]]))
    }
  }
}
helpers <- character(0)
repeat {
  found <- names(bodies)[vapply(bodies, uses, logical(1), helpers = helpers)]
  if (setequal(found, helpers)) break
  helpers <- found
}

files <- list.files(tests, "^test-.*\\.R$")
needs <- vapply(file.path(tests, files), function(path) {
  return(uses(words(readLines(path)), helpers))
}, logical(1), USE.NAMES = FALSE)
files <- sub("^test-(.*)\\.R$", "\\1", files)
# This file names cmdstanr as the backend of its fits and compiles nothing.
needs[files == "refit"] <- FALSE
hits <- vapply(files, function(f) {
  return(sum(vapply(filters, grepl, logical(1), x = f, perl = TRUE)))
}, integer(1), USE.NAMES = FALSE)

problems <- c(
  sprintf("Test file %s needs a group and is in none.", files[
    needs & hits == 0L
  ]),
  sprintf("Test file %s is in more than one group.", files[hits > 1L]),
  sprintf(
    "Test file %s is in a group and does not need one.",
    files[!needs & hits > 0L]
  ),
  sprintf("Group %s matches no test file.", groups[
    !vapply(filters, function(p) {
      return(any(grepl(p, files, perl = TRUE)))
    }, logical(1))
  ])
)
if (length(problems) > 0L) {
  writeLines(problems)
  quit(status = 1L)
}
cat(
  "Each of the", sum(needs), "test files that need a group is in one, and",
  sum(!needs), "need none.\n"
)
