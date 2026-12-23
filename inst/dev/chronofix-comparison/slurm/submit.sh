#!/bin/bash
# Submits the study: install, then an array with one task per line list, then
# the summary. The array starts once the install has succeeded. The summary
# starts once every task has ended, and names the fits that are missing.
#
#   slurm/submit.sh [SBATCH OPTIONS]
#
# The options go to the array, such as `--time`, `--mem` or `--exclude`.
# `--test-only` checks all three jobs without submitting them. sbatch also
# reads `SBATCH_PARTITION`, which sets the partition of all three.
#
# These environment variables pick what to run.
#
#   CC_SETTINGS  settings, comma separated (all)
#   CC_SIZES     sizes, comma separated (all)
#   CC_REPS      the first so many line lists of each (all)
#   CC_TOOLS     tools to fit, comma separated (epidisttree,chronofix)
#   CC_MAX_TASKS tasks that run at once (16, or 8 with 1000 people)
#
# And these set the paths. The defaults are relative to $HOME and to the clone
# that holds this script.
#
#   CC_R_MODULE  module that provides R, empty for none (R/4.4.0)
#   CC_LIB       R library to install into and use ($HOME/R/chronofix-study)
#   CC_EXTRA_LIB  library that holds epidisttree's dependencies (brms,
#                epidist, primarycensored, rstan) after CC_LIB
#                ($HOME/R/4.4)
#   CC_REPO      local package repository made by prepare-chronofix.R
#                ($HOME/chronofix-repo)
#   CC_CMDSTAN   CmdStan to copy (the newest of $HOME/.cmdstan/cmdstan-*)
#   CC_PKG       clone of epidisttree to install (the clone of this script)
#   CC_BUILD     folder for the copy of CmdStan and the compiled models
#                ($HOME/chronofix-comparison/build)
#   CC_OUT       results folder ($HOME/chronofix-comparison/results)
#   CC_LOGS      log folder ($HOME/chronofix-comparison/logs)
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
base=$HOME/chronofix-comparison
export CC_R_MODULE=${CC_R_MODULE-R/4.4.0}
export CC_LIB=${CC_LIB:-$HOME/R/chronofix-study}
export CC_EXTRA_LIB=${CC_EXTRA_LIB-$HOME/R/4.4}
export CC_REPO=${CC_REPO:-$HOME/chronofix-repo}
export CC_CMDSTAN=${CC_CMDSTAN:-$(ls -d "$HOME"/.cmdstan/cmdstan-* | sort -V | tail -n 1)}
export CC_PKG=${CC_PKG:-$(cd "$here/../../../.." && pwd)}
export CC_STUDY=$here/..
export CC_BUILD=${CC_BUILD:-$base/build}
export CC_OUT=${CC_OUT:-$base/results}
CC_LOGS=${CC_LOGS:-$base/logs}
mkdir -p "$CC_LOGS"

if [ -n "$CC_R_MODULE" ]; then module load "$CC_R_MODULE"; fi
read -r tasks limit at_once < <(
  R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}" Rscript "$here/array.R"
)
test -n "$tasks"
array="$tasks%${CC_MAX_TASKS:-$at_once}"
echo "tasks $array, up to $limit each"

# submit SCRIPT LOG [OPTIONS] prints the id of the job.
submit() {
  local script=$1 log=$2
  shift 2
  sbatch --parsable --export=ALL --output="$CC_LOGS/$log.out" "$@" \
    "$here/$script"
}
if [[ " $* " == *" --test-only "* ]]; then
  submit install.sbatch %x_%j --test-only
  submit fit.sbatch %x_%A_%a --array="$array" --time="$limit" "$@"
  submit summarise.sbatch %x_%j --test-only
  exit
fi
install=$(submit install.sbatch %x_%j)
fit=$(submit fit.sbatch %x_%A_%a --dependency="afterok:$install" \
  --kill-on-invalid-dep=yes \
  --array="$array" --time="$limit" "$@")
summarise=$(submit summarise.sbatch %x_%j --dependency="afterany:$fit")
echo "install $install, fits $fit, summary $summarise"
