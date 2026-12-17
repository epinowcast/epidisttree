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
# chronofix is taken at the commit the Ebola article used (see the
# chronofix-fits release), so the study is repeatable.
sha <- "18dfb87fc54517b46c1fb83b57c3a17f56a628fb"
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

# A GitHub archive unpacks to `chronofix-<sha>`. It is rebuilt as a source
# package named by its version.
work <- tempfile()
dir.create(work)
archive <- file.path(work, "chronofix.tar.gz")
download.file(
  paste0("https://github.com/epic-ic/chronofix/archive/", sha, ".tar.gz"),
  archive,
  mode = "wb"
)
untar(archive, exdir = work)
unpacked <- list.dirs(work, recursive = FALSE)
unpacked <- unpacked[grepl("chronofix-", basename(unpacked))]
stopifnot(length(unpacked) == 1)
desc_path <- file.path(unpacked, "DESCRIPTION")
version <- read.dcf(desc_path, "Version")[1]
file.rename(unpacked, file.path(work, "chronofix"))
owd <- setwd(work)
tar(
  file.path(contrib, paste0("chronofix_", version, ".tar.gz")), "chronofix",
  compression = "gzip", tar = "internal"
)
setwd(owd)
desc_path <- file.path(work, "chronofix", "DESCRIPTION")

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
cat("missing:", missing, "\n")
if (length(missing) > 0) {
  download.packages(missing, contrib, repos = repos, type = "source")
}
tools::write_PACKAGES(contrib, type = "source")
cat("repository:", repo, "\n")
