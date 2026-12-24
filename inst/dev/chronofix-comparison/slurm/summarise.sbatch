#!/bin/bash
#SBATCH --job-name=cc-summarise
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
# Summarises the saved fits. It fails, once its files are written, if any fit
# is missing, and names them in the log. submit.sh sets the paths.
set -euo pipefail
if [ -n "${CC_R_MODULE:-}" ]; then module load "$CC_R_MODULE"; fi
export R_LIBS_USER="$CC_LIB${CC_EXTRA_LIB:+:$CC_EXTRA_LIB}"
Rscript "$CC_STUDY/summarise.R"
echo "SUMMARISE DONE"
