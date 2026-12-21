# epidisttree fits that are too slow to run in an article knit are fitted by
# the fit-epidisttree workflow and stored as assets of the
# `epidisttree-fits` release. An article declares its fits in the chunks it
# marks `edtfit = TRUE`. Run in order, those chunks must define `edt_fits`:
# a list of `fn`, `dir` and `args`. `fn` fits and post-processes one fit
# and returns its draws, not the whole fit. `args` is a list with the
# argument list of each fit. Knits download the stored draws into `dir` and
# read them, so a knit in CI never fits. Run from the package root.

# The .Rmd.orig files with chunks marked `edtfit = TRUE` whose name, such as
# `ebola-pooling`, or path matches the regular expression `pattern`.
edt_fit_sources <- function(pattern = "") {
  files <- c(
    Sys.glob(file.path("vignettes", "*.Rmd.orig")),
    Sys.glob(file.path("vignettes", "articles", "*.Rmd.orig"))
  )
  name <- sub("[.]Rmd[.]orig$", "", basename(files))
  files <- files[
    grepl(pattern, name, perl = TRUE) | grepl(pattern, files, perl = TRUE)
  ]
  marked <- vapply(files, \(f) length(edt_fit_chunks(f)) > 0, logical(1))
  return(files[marked])
}

# The code of the chunks in `file` marked `edtfit = TRUE`, in order.
edt_fit_chunks <- function(file) {
  src <- readLines(file)
  starts <- grep("^```\\{r .*edtfit *= *TRUE", src)
  ends <- grep("^```\\s*$", src)
  return(lapply(starts, \(s) {
    last <- min(ends[ends > s])
    return(src[seq_len(last - s - 1) + s])
  }))
}

# The package root above `file`, where the DESCRIPTION is.
edt_package_root <- function(file) {
  path <- normalizePath(dirname(file))
  while (!file.exists(file.path(path, "DESCRIPTION"))) {
    parent <- dirname(path)
    if (parent == path) {
      stop("No DESCRIPTION above ", file, call. = FALSE)
    }
    path <- parent
  }
  return(path)
}

# The hash of what every fit of `file` depends on besides its arguments:
# the marked chunks without comments or blank lines, the version of the
# package and the md5 of its R and Stan files. A change to any of them
# refits every fit of the file, so a fix to the package never leaves a
# stale fit.
edt_fit_context <- function(file) {
  code <- unlist(edt_fit_chunks(file))
  code <- trimws(sub("(^|\\s)#.*$", "", code))
  code <- code[nzchar(code)]
  root <- edt_package_root(file)
  src <- c(
    list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE),
    list.files(
      file.path(root, "inst", "stan"),
      pattern = "[.]stan$", full.names = TRUE
    )
  )
  src <- src[order(basename(src))]
  return(list(
    code = code,
    version = as.character(utils::packageVersion("epidisttree")),
    src = unname(tools::md5sum(src))
  ))
}

# The key of a fit: an md5 of its arguments and `context`. A serialised
# object starts with a 14 byte header that records the R version, which is
# dropped so a new R release does not force a refit.
edt_fit_key <- function(args, context) {
  key <- serialize(list(args, context), NULL, version = 2)[-(1:14)]
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  writeBin(key, path)
  return(unname(tools::md5sum(path)))
}

# The release asset that holds the draws of `key` for the article `name`.
edt_fit_asset <- function(name, key) {
  return(paste0(name, "--", key, ".rds"))
}

# Runs the marked chunks of `file` from its folder and returns its
# `edt_fits`.
edt_fit_declaration <- function(file) {
  code <- unlist(edt_fit_chunks(file))
  owd <- setwd(dirname(file))
  on.exit(setwd(owd), add = TRUE)
  env <- new.env(parent = globalenv())
  eval(parse(text = code), envir = env)
  return(env$edt_fits)
}

# Every declared fit of the sources matching `pattern`, with its source,
# index, key and asset name.
edt_fit_jobs <- function(pattern = "") {
  out <- lapply(edt_fit_sources(pattern), \(file) {
    fits <- edt_fit_declaration(file)
    context <- edt_fit_context(file)
    keys <- vapply(fits$args, edt_fit_key, character(1), context = context)
    name <- sub("[.]Rmd[.]orig$", "", basename(file))
    return(data.frame(
      file = file, index = seq_along(keys), key = keys,
      asset = edt_fit_asset(name, keys), stringsAsFactors = FALSE
    ))
  })
  if (length(out) == 0) {
    return(data.frame(
      file = character(), index = integer(), key = character(),
      asset = character(), stringsAsFactors = FALSE
    ))
  }
  return(do.call(rbind, out))
}

# Fits fit `index` of `file`, checks its key and saves its draws and
# the seconds the fit took under its release asset name in `out_dir`.
edt_fit_run <- function(file, index, key, out_dir) {
  fits <- edt_fit_declaration(file)
  context <- edt_fit_context(file)
  fit_args <- fits$args[[index]]
  if (edt_fit_key(fit_args, context) != key) {
    stop("The key of fit ", index, " of ", file, " changed", call. = FALSE)
  }
  started <- Sys.time()
  draws <- do.call(fits$fn, fit_args)
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  name <- sub("[.]Rmd[.]orig$", "", basename(file))
  path <- file.path(out_dir, edt_fit_asset(name, key))
  saveRDS(list(draws = draws, seconds = seconds, args = fit_args), path)
  return(path)
}

# Wraps `fn` so that a call reads the stored draws for its arguments. If
# there is none, the call fails when `EDT_FITS_NO_FIT` is set, as in CI
# knits, and otherwise fits and stores it, as in a local knit. `file` is the
# article source, whose marked chunks give the key.
stored_edt_fits <- function(fn, dir, file) {
  force(fn)
  context <- edt_fit_context(file)
  return(function(...) {
    key <- edt_fit_key(list(...), context)
    path <- file.path(dir, paste0(key, ".rds"))
    if (file.exists(path)) {
      return(readRDS(path)$draws)
    }
    name <- basename(dir)
    if (nzchar(Sys.getenv("EDT_FITS_NO_FIT"))) {
      stop(
        "The draws ", edt_fit_asset(name, key), " are not on the ",
        "epidisttree-fits release. Declare the fit in the `edt_fits` of ",
        "the article and run the fit-epidisttree workflow.",
        call. = FALSE
      )
    }
    started <- Sys.time()
    draws <- fn(...)
    seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(list(draws = draws, seconds = seconds, args = list(...)), path)
    return(draws)
  })
}
