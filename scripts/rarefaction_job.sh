#!/bin/bash
#SBATCH -p normal
#SBATCH -J rarefaction
#SBATCH --cpus-per-task=4
#SBATCH --mem=500G
#SBATCH --output=/your_directory/logs/%x_%j.out
#SBATCH --error=/your_directory/logs/%x_%j.err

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
source('/your_directory/scripts/paths.R')
source('/your_directory/scripts/libraries.R')
source('/your_directory/scripts/plotting_parameters_loading.r')

# Run the rarefaction script
source('/your_directory/scripts/$SCRIPT')
"
