#!/bin/bash
#SBATCH --job-name=cc-install
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/home/lshsa2/hpc-logs/%x_%j.out
# Installs chronofix and the packages it needs into ~/R/4.4 from the local
# repository that prepare-chronofix.R built on the login node, then installs
# epidisttree from the clone, which must be on the branch to run.
set -euo pipefail
module load R/4.4.0
export R_LIBS_USER=~/R/4.4
Rscript -e '
  repo <- paste0("file://", path.expand("~/R/dev/chronofix-repo"))
  install.packages(
    "chronofix", lib = path.expand("~/R/4.4"), repos = repo, type = "source",
    Ncpus = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
  )
  library(chronofix)
  cat("chronofix", as.character(packageVersion("chronofix")), "OK\n")
'
R CMD INSTALL ~/code/epinowcast/epidisttree
echo "INSTALL DONE"
