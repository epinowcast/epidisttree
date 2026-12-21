# Run on the login node (it only downloads). Collects the sources of
# chronofix, epidisttree's dependencies and everything they need that the
# HPC library lacks or holds too old, into a local package repository, so
# that `install.sbatch` can build them on a compute node without internet.
#
#   Rscript prepare-chronofix.R LIB REPO [INSTALLED_CSV]
#
# `LIB` is the R library the packages will be installed into, so those it
# already holds are skipped. `REPO` is the folder to make the package
# repository in. They are the `CC_LIB` and `CC_REPO` of `submit.sh`.
# With `INSTALLED_CSV`, a file with the columns Package and Version, the
# installed packages are read from it, nothing is downloaded or built, and
# the packages that would be fetched are printed. It checks what an HPC
# library lacks without a job.
#
# The GitHub packages are taken at pinned commits, so the study is
# repeatable, and the commits are written to `REPO/PINS`. monty and the
# other packages are the versions the repositories below serve.
pins <- c(
  chronofix = "c6b8cdfa4a50935fbfe737632811d5fd89b45cea",
  epidist = "c3173947e2ee11ae051a8b5cbf84dbf46983516a",
  primarycensored = "3e244edcebb0410f0617cd3afb02854cd679a571"
)
owners <- c(
  chronofix = "epic-ic", epidist = "epinowcast",
  primarycensored = "epinowcast"
)
# What fit.R loads or calls that no package above imports.
extra <- c("posterior", "rstan", "cmdstanr", "parallelly", "dplyr", "purrr", "tidyr", "tibble")
args <- commandArgs(FALSE)
here <- dirname(sub("^--file=", "", args[grepl("^--file=", args)][1]))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
lib <- path.expand(args[1])
repo <- path.expand(args[2])
dry <- length(args) == 3
contrib <- file.path(repo, "src", "contrib")
repos <- c(
  CRAN = "https://cloud.r-project.org",
  mrc = "https://mrc-ide.r-universe.dev",
  stan = "https://stan-dev.r-universe.dev"
)

# Downloads a GitHub archive, which unpacks to `<name>-<sha>`, and rebuilds
# it as a source package named by its version. Returns its DESCRIPTION.
github_source <- function(name) {
  work <- tempfile()
  dir.create(work)
  archive <- file.path(work, "archive.tar.gz")
  download.file(
    paste0(
      "https://github.com/", owners[[name]], "/", name, "/archive/",
      pins[[name]], ".tar.gz"
    ),
    archive,
    mode = "wb", quiet = TRUE
  )
  untar(archive, exdir = work)
  unpacked <- list.dirs(work, recursive = FALSE)
  unpacked <- unpacked[grepl(paste0(name, "-"), basename(unpacked))]
  stopifnot(length(unpacked) == 1)
  version <- read.dcf(file.path(unpacked, "DESCRIPTION"), "Version")[1]
  file.rename(unpacked, file.path(work, name))
  owd <- setwd(work)
  on.exit(setwd(owd))
  tar(
    file.path(contrib, paste0(name, "_", version, ".tar.gz")), name,
    compression = "gzip", tar = "internal"
  )
  return(file.path(work, name, "DESCRIPTION"))
}

# The packages and minimum versions in a dependency field.
parse_reqs <- function(x) {
  x <- trimws(unlist(strsplit(x[!is.na(x)], ",")))
  x <- x[nzchar(x)]
  name <- trimws(sub("\\s*\\(.*", "", x))
  min <- ifelse(
    grepl(">=", x), trimws(sub(".*>=\\s*([^) ]+).*", "\\1", x)), NA_character_
  )
  keep <- !name %in% c("R", "stats", "utils", "methods", "tools", "grid")
  return(data.frame(name = name[keep], min = min[keep]))
}

dir.create(contrib, recursive = TRUE, showWarnings = FALSE)
if (dry) {
  inst_csv <- read.csv(args[3])
  installed <- setNames(inst_csv$Version, inst_csv$Package)
  desc <- function(name) {
    url <- paste0(
      "https://raw.githubusercontent.com/", owners[[name]], "/", name, "/",
      pins[[name]], "/DESCRIPTION"
    )
    f <- tempfile()
    download.file(url, f, quiet = TRUE)
    return(f)
  }
} else {
  desc <- function(name) github_source(name)
  ip <- installed.packages(c(lib, .Library))
  installed <- setNames(ip[, "Version"], rownames(ip))
}
fields <- c("Depends", "Imports", "LinkingTo")
roots <- list()
for (name in names(pins)) {
  d <- desc(name)
  roots[[name]] <- do.call(rbind, lapply(fields, \(f) parse_reqs(read.dcf(d, f)[1])))
}
# epidisttree's own imports are those of this clone.
epidisttree_desc <- normalizePath(file.path(here, "..", "..", "..", "..", "DESCRIPTION"))
roots$epidisttree <- do.call(
  rbind, lapply(fields, \(f) parse_reqs(read.dcf(epidisttree_desc, f)[1]))
)
roots$extra <- data.frame(name = extra, min = NA_character_)
req <- do.call(rbind, roots)
# The GitHub packages and epidisttree are installed from source below.
own <- c(names(pins), "epidisttree")
req <- req[!req$name %in% own, ]

ap <- available.packages(repos = repos, type = "source")
# The packages needed, with the minimum version each requires.
need <- unique(c(
  req$name,
  unlist(tools::package_dependencies(
    unique(req$name), ap, which = c("Depends", "Imports", "LinkingTo"),
    recursive = TRUE
  ))
))
need <- setdiff(need, c("R", own, "stats", "utils", "methods", "tools", "grid"))
mins <- list()
for (p in need) {
  reqs <- req$min[req$name == p]
  for (q in union(need, own)) {
    if (q %in% rownames(ap)) {
      r <- parse_reqs(unlist(ap[q, fields]))
      reqs <- c(reqs, r$min[r$name == p])
    }
  }
  mins[[p]] <- reqs[!is.na(reqs)]
}
too_old <- vapply(need, function(p) {
  if (!p %in% names(installed)) return(TRUE)
  return(any(vapply(
    mins[[p]], \(m) package_version(installed[[p]]) < m, logical(1)
  )))
}, logical(1))
fetch <- need[too_old]
cat("to fetch:", fetch, "\n")
if (dry) quit(save = "no")

# jpeg needs the libjpeg headers, which some compute nodes lack. It builds in
# seconds, so it is built here, on the login node, rather than in the job.
if (!"jpeg" %in% rownames(installed.packages(c(lib, .Library)))) {
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  install.packages("jpeg", lib = lib, repos = repos, type = "source")
}
if (length(fetch) > 0) {
  download.packages(fetch, contrib, repos = repos, type = "source")
}
tools::write_PACKAGES(contrib, type = "source")
# What the install job installs, dependencies first, by name.
writeLines(unique(c(fetch, "monty", names(pins))), file.path(repo, "INSTALL"))
writeLines(
  paste0(names(pins), " ", owners[names(pins)], " ", pins),
  file.path(repo, "PINS")
)
cat("repository:", repo, "\n")
