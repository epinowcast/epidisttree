# Run on the login node (it only downloads). Collects the sources of
# chronofix and of the packages it needs that the HPC lacks into a local
# package repository, so that `install.sbatch` can build them on a
# compute node without internet.
#
#   Rscript prepare-chronofix.R LIB REPO
#
# `LIB` is the R library the packages will be installed into, so those it
# already holds are skipped. `REPO` is the folder to make the package
# repository in. They are the `CC_LIB` and `CC_REPO` of `submit.sh`.
#
# chronofix is taken at a pinned commit (version 0.1.0), so the study is
# repeatable. monty is the version the mrc-ide r-universe serves, which
# chronofix 0.1.0 works with. epidist and primarycensored are pinned too, as
# epidisttree needs their development versions.
chronofix_sha <- "c6b8cdfa4a50935fbfe737632811d5fd89b45cea"
epidist_sha <- "d17243aea40c054b3c803bd2b93a31ee0217114f"
primarycensored_sha <- "53ff528086128fdf5a496611207e7ae6c07d13a9"
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
lib <- path.expand(args[1])
repo <- path.expand(args[2])
contrib <- file.path(repo, "src", "contrib")
dir.create(contrib, recursive = TRUE, showWarnings = FALSE)
repos <- c(
  CRAN = "https://cloud.r-project.org",
  mrc = "https://mrc-ide.r-universe.dev"
)

# Downloads a GitHub archive, which unpacks to `<name>-<sha>`, and rebuilds
# it as a source package named by its version, with the commit in its
# DESCRIPTION. Returns the path of that file.
github_source <- function(owner, name, sha) {
  work <- tempfile()
  dir.create(work)
  archive <- file.path(work, "archive.tar.gz")
  download.file(
    paste0("https://github.com/", owner, "/", name, "/archive/", sha, ".tar.gz"),
    archive,
    mode = "wb"
  )
  untar(archive, exdir = work)
  unpacked <- list.dirs(work, recursive = FALSE)
  unpacked <- unpacked[grepl(paste0(name, "-"), basename(unpacked))]
  stopifnot(length(unpacked) == 1)
  version <- read.dcf(file.path(unpacked, "DESCRIPTION"), "Version")[1]
  file.rename(unpacked, file.path(work, name))
  desc <- file.path(work, name, "DESCRIPTION")
  writeLines(c(readLines(desc), paste("RemoteSha:", sha)), desc)
  owd <- setwd(work)
  on.exit(setwd(owd))
  tar(
    file.path(contrib, paste0(name, "_", version, ".tar.gz")), name,
    compression = "gzip", tar = "internal"
  )
  return(desc)
}
desc_path <- github_source("epic-ic", "chronofix", chronofix_sha)
github_source("epinowcast", "epidist", epidist_sha)
github_source("epinowcast", "primarycensored", primarycensored_sha)

ap <- available.packages(repos = repos, type = "source")
# jpeg needs the libjpeg headers, which some compute nodes lack. It builds in
# seconds, so it is built here, on the login node, rather than in the job.
if (!"jpeg" %in% rownames(installed.packages(c(lib, .Library)))) {
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  install.packages("jpeg", lib = lib, repos = repos, type = "source")
}
imports <- trimws(sub(
  "\\s*\\(.*", "",
  strsplit(read.dcf(desc_path, "Imports")[1], ",")[[1]]
))
imports <- setdiff(imports[nzchar(imports)], c("stats", "utils", "methods"))
need <- unique(c(
  imports,
  unlist(tools::package_dependencies(
    imports, ap,
    which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE
  ))
))
have <- rownames(installed.packages(c(lib, .Library)))
missing <- setdiff(need, c(have, "R"))
# litedown (needed by ggtext) requires xfun >= 0.63, and an older xfun in the
# site library stops it installing, so a newer xfun goes in the library.
installed <- installed.packages(c(lib, .Library))
if (
  !"xfun" %in% rownames(installed) ||
    package_version(installed["xfun", "Version"]) < "0.63"
) {
  missing <- union(missing, "xfun")
}
cat("missing:", missing, "\n")
if (length(missing) > 0) {
  download.packages(missing, contrib, repos = repos, type = "source")
}
tools::write_PACKAGES(contrib, type = "source")
cat("repository:", repo, "\n")
