#!/bin/bash
#SBATCH --job-name=cc-install
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
# Installs chronofix, the packages it needs, epidist and primarycensored into
# the library `CC_LIB` from the local repository `CC_REPO` that prepare-chronofix.R built on the login
# node, then installs epidisttree from the clone `CC_PKG`, which must be on
# the commit to run. Last it compiles the Stan models into `CC_BUILD`. The
# paths come from the environment, set by submit.sh.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}"
mkdir -p "$CC_LIB"
# Some nodes lack the libxml2 headers, which igraph then fails to build with.
# Without xml2-config and pkg-config on the path, igraph builds without its
# GraphML support, which chronofix does not use.
shim=$(mktemp -d "${TMPDIR:-/tmp}/cc-shim-XXXXXX")
trap 'rm -rf "$shim"' EXIT
for tool in xml2-config pkg-config; do
  printf '#!/bin/sh\nexit 1\n' > "$shim/$tool"
  chmod +x "$shim/$tool"
done
export PATH="$shim:$PATH"
Rscript -e '
  lib <- Sys.getenv("CC_LIB")
  install.packages(
    c("xfun", "monty", "chronofix", "primarycensored", "epidist"),
    lib = lib, repos = paste0("file://", Sys.getenv("CC_REPO")),
    type = "source", Ncpus = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
  )
  library(chronofix)
  cat("chronofix", as.character(packageVersion("chronofix")), "OK\n")
'
R CMD INSTALL -l "$CC_LIB" "$CC_PKG"

Rscript -e '
  cat(R.version.string, "\n")
  for (p in c(
    "epidisttree", "epidist", "primarycensored", "brms", "cmdstanr", "rstan",
    "chronofix", "monty"
  )) {
    sha <- packageDescription(p)$RemoteSha
    if (is.null(sha)) sha <- "not recorded"
    cat(p, as.character(packageVersion(p)), "commit", sha, "\n")
  }
  # A package installed from a source file has no commit. These identify the
  # version of its Stan and C++ code instead.
  dirs <- system.file(c("include", "stan"), package = "primarycensored")
  sums <- tools::md5sum(list.files(dirs, recursive = TRUE, full.names = TRUE))
  cat(paste(sums, sub(".*/primarycensored/(include|stan)", "\\1", names(sums))), sep = "\n")
'

# Compiled models load a library from the CmdStan they were compiled with, so
# the study has its own copy, which no other work rebuilds.
mkdir -p "$CC_BUILD"
if [ ! -d "$CC_BUILD/cmdstan" ]; then
  rm -rf "$CC_BUILD/cmdstan-part"
  cp -a "$CC_CMDSTAN" "$CC_BUILD/cmdstan-part"
  mv "$CC_BUILD/cmdstan-part" "$CC_BUILD/cmdstan"
fi
# The models are compiled here once. The folder is then read only, so a task
# of the array that tried to write to it would fail.
export CMDSTAN="$CC_BUILD/cmdstan" CC_MODELS="$CC_BUILD/models"
mkdir -p "$CC_MODELS"
chmod u+w "$CC_MODELS"
export TMPDIR="$shim"
Rscript "$CC_STUDY/fit.R" compile
chmod a-w "$CC_MODELS"
echo "INSTALL DONE"
