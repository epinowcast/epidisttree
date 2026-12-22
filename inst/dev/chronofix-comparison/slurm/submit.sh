#!/bin/bash
# Submits one job of the study with its paths set.
#
#   slurm/submit.sh JOB [SBATCH OPTIONS]
#
# JOB is install, n100, n300 or n1000. Anything after it goes to sbatch, so
# `--test-only` checks a job without submitting it, and `--partition`,
# `--cpus-per-task`, `--mem` or `--time` override the defaults in the
# sbatch files.
#
# Paths and names come from these environment variables. The defaults are
# relative to $HOME and to the clone that holds this script.
#
#   CC_R_MODULE  module that provides R, empty for none (R/4.4.0)
#   CC_LIB       R library to install into and use ($HOME/R/chronofix-study)
#   CC_EXTRA_LIB  library that holds epidisttree's dependencies (brms,
#                epidist, primarycensored, rstan) after CC_LIB
#                ($HOME/R/4.4)
#   CC_REPO      local package repository made by prepare-chronofix.R
#                ($HOME/chronofix-repo)
#   CC_CMDSTAN   CmdStan folder (the newest of $HOME/.cmdstan/cmdstan-*)
#   CC_PKG       clone of epidisttree to install (the clone of this script)
#   CC_OUT       results folder ($HOME/chronofix-comparison/results)
#   CC_LOGS      log folder ($HOME/chronofix-comparison/logs)
#   CC_TOOLS     tools to fit, comma separated (epidisttree,latent,chronofix)
#   CC_INSTALL_EPIDISTTREE  0 to leave epidisttree alone in `install` (1)
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
job=${1:?usage: submit.sh install|n100|n300|n1000 [sbatch options]}
shift
case "$job" in
  install) script=install.sbatch ;;
  n100 | n300 | n1000) script=fit-$job.sbatch ;;
  *) echo "unknown job: $job" >&2; exit 1 ;;
esac
export CC_R_MODULE=${CC_R_MODULE-R/4.4.0}
export CC_LIB=${CC_LIB:-$HOME/R/chronofix-study}
export CC_EXTRA_LIB=${CC_EXTRA_LIB-$HOME/R/4.4}
export CC_REPO=${CC_REPO:-$HOME/chronofix-repo}
export CC_CMDSTAN=${CC_CMDSTAN:-$(ls -d "$HOME"/.cmdstan/cmdstan-* | sort -V | tail -n 1)}
export CC_PKG=${CC_PKG:-$(cd "$here/../../../.." && pwd)}
export CC_STUDY=$here/..
export CC_OUT=${CC_OUT:-$HOME/chronofix-comparison/results}
CC_LOGS=${CC_LOGS:-$HOME/chronofix-comparison/logs}
mkdir -p "$CC_LOGS"
sbatch --export=ALL --output="$CC_LOGS/%x_%j.out" "$@" "$here/$script"
