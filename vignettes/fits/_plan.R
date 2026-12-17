# Lists and runs the chronofix fits that the articles use. An article
# declares its fits in the chunks it marks with the chunk option
# `chronofix = TRUE`. Run in order, those chunks must define
# `chronofix_fits`: a list of `fn`, `dir`, `extra` and `args`, the argument
# lists of every fit the article uses, and optionally `packages`, what the
# fit depends on (see `stored_depends()`, `"chronofix"` by default). Run from
# the package root.
source(file.path("vignettes", "fits", "_stored-fits.R"))

# The .Rmd.orig files with chunks marked `chronofix = TRUE` whose name,
# such as `ebola`, or path matches the regular expression `pattern`.
chronofix_sources <- function(pattern = "") {
  files <- c(
    Sys.glob(file.path("vignettes", "*.Rmd.orig")),
    Sys.glob(file.path("vignettes", "articles", "*.Rmd.orig"))
  )
  name <- sub("[.]Rmd[.]orig$", "", basename(files))
  files <- files[
    grepl(pattern, name, perl = TRUE) | grepl(pattern, files, perl = TRUE)
  ]
  marked <- vapply(
    files, \(f) length(chronofix_chunks(f)) > 0, logical(1)
  )
  return(files[marked])
}

# The code of the chunks in `file` marked `chronofix = TRUE`, in order.
chronofix_chunks <- function(file) {
  src <- readLines(file)
  starts <- grep("^```\\{r .*chronofix *= *TRUE", src)
  ends <- grep("^```\\s*$", src)
  return(lapply(starts, \(s) {
    last <- min(ends[ends > s])
    return(src[seq_len(last - s - 1) + s])
  }))
}

# Runs the marked chunks of `file` from its folder and returns its
# `chronofix_fits`.
chronofix_declaration <- function(file) {
  code <- unlist(chronofix_chunks(file))
  owd <- setwd(dirname(file))
  on.exit(setwd(owd), add = TRUE)
  env <- new.env(parent = globalenv())
  eval(parse(text = code), envir = env)
  return(env$chronofix_fits)
}

# What the fits of a declaration depend on.
fits_packages <- function(fits) {
  return(if (is.null(fits$packages)) "chronofix" else fits$packages)
}

# Every declared fit of the sources matching `pattern`, with its source,
# index, key and asset name.
chronofix_jobs <- function(pattern = "") {
  out <- lapply(chronofix_sources(pattern), \(file) {
    fits <- chronofix_declaration(file)
    keys <- vapply(
      fits$args, \(x) chronofix_key(fits$fn, x, fits$extra, fits_packages(fits)),
      character(1)
    )
    return(data.frame(
      file = file, index = seq_along(keys), key = keys,
      asset = chronofix_asset(fits$dir, keys),
      stringsAsFactors = FALSE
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

# Fits fit `index` of `file`, checks its key and saves the summary under
# its release asset name in `out_dir`.
chronofix_fit <- function(file, index, key, out_dir) {
  fits <- chronofix_declaration(file)
  fit_args <- fits$args[[index]]
  if (chronofix_key(fits$fn, fit_args, fits$extra, fits_packages(fits)) != key) {
    stop("The key of fit ", index, " of ", file, " changed", call. = FALSE)
  }
  out <- do.call(fits$fn, fit_args)
  path <- file.path(out_dir, chronofix_asset(fits$dir, key))
  saveRDS(out, path)
  return(path)
}
