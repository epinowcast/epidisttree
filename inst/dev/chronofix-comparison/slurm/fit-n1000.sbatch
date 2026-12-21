#!/bin/bash
#SBATCH --job-name=cc-fit-n1000
#SBATCH --partition=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=24:00:00
# Fits epidisttree and chronofix to every replicate of the size 1000 line
# lists, 16 fits at once on one core each. Fits that were saved by an
# earlier run are skipped, so the job can be submitted again to resume.
# The paths come from the environment, set by submit.sh. The log file is
# set there too, as `#SBATCH --output` cannot read variables.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}"
export CMDSTAN="$CC_CMDSTAN"
export OMP_NUM_THREADS=1
export CC_SIZES=1000
mkdir -p "$CC_OUT"
# Stan compiles in the temporary folder, which is removed at the end.
export TMPDIR=$(mktemp -d "${TMPDIR:-/tmp}/cc-fit-XXXXXX")
trap 'rm -rf "$TMPDIR"' EXIT
cd "$CC_STUDY"
Rscript -e 'cat(R.version.string, "\n"); for (p in c("epidisttree", "epidist", "primarycensored", "brms", "cmdstanr", "chronofix")) cat(p, as.character(packageVersion(p)), "\n")'
Rscript fit.R
echo "FIT DONE"
