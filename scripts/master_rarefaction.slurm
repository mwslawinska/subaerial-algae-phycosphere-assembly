#!/bin/bash
#SBATCH -p normal
#SBATCH -J rarefaction_master
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/logs/master_raref.%J.out
#SBATCH --error=/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/logs/master_raref.%J.err

# Directory where scripts live
SCRIPT_DIR=/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts

# Submit each rarefaction job separately
sbatch --job-name=rarefaction_16S_Eifel10000   ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_16S_Eifel10000.r
sbatch --job-name=rarefaction_16S_flask        ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_16S_flask.R
sbatch --job-name=rarefaction_16S_soil         ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_16S_soil.R
sbatch --job-name=rarefaction_ITS_Eifel25      ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_ITS_Eifel25.r
sbatch --job-name=rarefaction_ITS_Eifel        ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_ITS_Eifel.R
sbatch --job-name=rarefaction_ITS_soil         ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_ITS_soil.R
sbatch --job-name=rarefaction_16S_Eifel25_batch      ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_16S_Eifel25_batch.r
sbatch --job-name=rarefaction_16S_soil7k      ${SCRIPT_DIR}/rarefaction_job.sh rarefaction_16S_soil_7k.r

echo "All rarefaction jobs submitted."