#!/bin/bash
#SBATCH --job-name=cc-install
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
# Installs chronofix, epidisttree's dependencies and the packages they need
# into the library `CC_LIB` from
# the local repository `CC_REPO` that prepare-chronofix.R built on the login
# node, then installs epidisttree from the clone `CC_PKG`, which must be on
# the commit to run. The paths come from the environment, set by submit.sh.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB"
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
  repo <- Sys.getenv("CC_REPO")
  # The packages prepare-chronofix.R chose, in the local repository, with
  # their dependencies, which are those it chose too.
  todo <- readLines(file.path(repo, "INSTALL"))
  install.packages(
    todo, lib = lib, repos = paste0("file://", repo), type = "source",
    Ncpus = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
  )
  for (p in c("chronofix", "epidist", "primarycensored", "brms", "rstan")) {
    cat(p, as.character(packageVersion(p, lib.loc = lib)), "OK\n")
  }
'
# CC_INSTALL_EPIDISTTREE=0 leaves epidisttree alone, as fits that are
# running use it.
if [ "${CC_INSTALL_EPIDISTTREE:-1}" = 1 ]; then
  R CMD INSTALL -l "$CC_LIB" "$CC_PKG"
fi
echo "INSTALL DONE"
