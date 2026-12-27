#!/bin/bash
#SBATCH --job-name=cc-fit
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# One task of the array, which simulates one line list and fits every tool to
# it in turn on one core, so the times of a line list are from one node. Fits
# saved by an earlier run are skipped. submit.sh sets the paths, the array,
# the time limit and the log file.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}"
export CMDSTAN="$CC_BUILD/cmdstan" CC_MODELS="$CC_BUILD/models"
export OMP_NUM_THREADS=1
# The node and its processor, as times are only comparable on one type.
echo "$(hostname): $(grep -m1 "model name" /proc/cpuinfo)"
# Each task has its own folder for the output of CmdStan.
export TMPDIR=$(mktemp -d "${TMPDIR:-/tmp}/cc-fit-XXXXXX")
trap 'rm -rf "$TMPDIR"' EXIT
Rscript "$CC_STUDY/fit.R" "$SLURM_ARRAY_TASK_ID"
echo "FIT DONE"
