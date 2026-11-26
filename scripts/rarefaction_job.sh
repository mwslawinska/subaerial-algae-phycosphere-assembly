#!/bin/bash
#SBATCH -p normal
#SBATCH -J rarefaction
#SBATCH --cpus-per-task=4
#SBATCH --mem=500G
#SBATCH --output=/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/logs/%x_%j.out
#SBATCH --error=/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/logs/%x_%j.err

# Arguments
SCRIPT=$1
if [ -z "$SCRIPT" ]; then
  echo "Usage: sbatch rarefaction_job.sh <R_script>"
  exit 1
fi

# Load
source ~/.bashrc

# Run R inline
Rscript --vanilla -e "
# Detect cores from SLURM
n_cores <- as.integer(Sys.getenv('SLURM_CPUS_PER_TASK', 1))
cat('Using', n_cores)

# Load shared setup files
source('/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts/paths.R')
source('/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts/libraries.R')
source('/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts/plotting_parameters_loading.r')

# Run the rarefaction script
source('/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts/$SCRIPT')
"
