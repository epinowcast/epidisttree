#!/bin/bash
#SBATCH --job-name=cc-fit-n300
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/home/lshsa2/hpc-logs/%x_%j.out
# Fits epidisttree and chronofix to every replicate of the size 300 line
# lists, 8 fits at once on one core each. Fits that were saved by an
# earlier run are skipped, so the job can be submitted again to resume.
set -euo pipefail
module load R/4.4.0
export R_LIBS_USER=~/R/4.4
export CMDSTAN=~/.cmdstan/cmdstan-2.40.0
export OMP_NUM_THREADS=1
export CC_SIZES=300
export CC_OUT=~/chronofix-comparison/results
# Stan compiles in the temporary folder, which is removed at the end.
export TMPDIR=$(mktemp -d "${TMPDIR:-/tmp}/cc-fit-XXXXXX")
trap 'rm -rf "$TMPDIR"' EXIT
mkdir -p "$CC_OUT"
cd ~/code/epinowcast/epidisttree/inst/dev/chronofix-comparison
Rscript -e 'cat(R.version.string, "\n"); for (p in c("epidisttree", "epidist", "primarycensored", "brms", "cmdstanr", "chronofix")) cat(p, as.character(packageVersion(p)), "\n")'
Rscript fit.R
echo "FIT DONE"
