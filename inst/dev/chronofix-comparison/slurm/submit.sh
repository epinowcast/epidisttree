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
#   CC_TIME_DEFAULT  yes to time the default model just before and just after
#                each latent fit, in the same task (no)
#   CC_MAX_TASKS tasks that run at once (35)
#   CC_JOBS      all (default), install for the install alone, or fits for
#                the array and its summary with no install
#   CC_AFTER     Slurm dependency of the array when CC_JOBS is fits, such as
#                afterok:123,afterany:124
#
# Several arrays can share one install. Submit it with every setting, size and
# tool they need, then each array with CC_JOBS=fits and CC_AFTER. The limit on
# tasks is for each array, so arrays that overlap have to share it out.
#
# And these set the paths. The defaults are relative to $HOME and to the clone
# that holds this script.
#
#   CC_R_MODULE  module that provides R, empty for none (R/4.4.0)
#   CC_LIB       R library to install into and use ($HOME/R/chronofix-study)
#   CC_EXTRA_LIB  library that holds epidisttree's other dependencies (such
#                as brms and rstan), read after CC_LIB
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
if [ $# -gt 0 ] && [[ $1 != -* ]]; then
  echo "usage: submit.sh [SBATCH OPTIONS]" >&2
  exit 1
fi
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
jobs=${CC_JOBS:-all}
case "$jobs" in all | install | fits) ;; *)
  echo "CC_JOBS is all, install or fits" >&2
  exit 1
  ;;
esac
if [ -n "${CC_AFTER:-}" ] && [ "$jobs" != fits ]; then
  echo "CC_AFTER is only for CC_JOBS=fits" >&2
  exit 1
fi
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
  if [ "$jobs" != fits ]; then submit install.sbatch %x_%j --test-only; fi
  if [ "$jobs" = install ]; then exit; fi
  submit fit.sbatch %x_%A_%a --array="$array" --time="$limit" "$@"
  submit summarise.sbatch %x_%j --test-only
  exit
fi
after=${CC_AFTER:-}
install=none
if [ "$jobs" != fits ]; then
  install=$(submit install.sbatch %x_%j)
  after="afterok:$install"
fi
if [ "$jobs" = install ]; then
  echo "install $install"
  exit
fi
wait_for=()
if [ -n "$after" ]; then
  wait_for=(--dependency="$after" --kill-on-invalid-dep=yes)
fi
fit=$(submit fit.sbatch %x_%A_%a ${wait_for[@]+"${wait_for[@]}"} \
  --array="$array" --time="$limit" "$@")
summarise=$(submit summarise.sbatch %x_%j --dependency="afterany:$fit")
echo "install $install, fits $fit, summary $summarise"
