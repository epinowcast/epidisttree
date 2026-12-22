#!/bin/bash
#SBATCH --job-name=cc-fit-n100
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=06:00:00
# Fits epidisttree and chronofix to every replicate of the size 100 line
# lists, 4 fits at once on one core each. Fits that were saved by an
# earlier run are skipped, so the job can be submitted again to resume.
# Times are only comparable between fits on the same type of node, so run
# every model on one type (`--nodelist` or `--partition` picks it).
# The published fits ran 8 at once on c26 (AMD EPYC 9654P): the latent model
# at 0d731a79 in job 8246573, and epidisttree at 623e0f1b and chronofix in
# job 8248630.
# The paths come from the environment, set by submit.sh. The log file is
# set there too, as `#SBATCH --output` cannot read variables.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}"
export CMDSTAN="$CC_CMDSTAN"
export OMP_NUM_THREADS=1
export CC_SIZES=100
mkdir -p "$CC_OUT"
# Stan compiles in the temporary folder, which is removed at the end.
export TMPDIR=$(mktemp -d "${TMPDIR:-/tmp}/cc-fit-XXXXXX")
trap 'rm -rf "$TMPDIR"' EXIT
cd "$CC_STUDY"
Rscript -e 'cat(R.version.string, "\n"); for (p in c("epidisttree", "epidist", "primarycensored", "brms", "cmdstanr", "chronofix")) cat(p, as.character(packageVersion(p)), "\n")'
Rscript fit.R
echo "FIT DONE"
