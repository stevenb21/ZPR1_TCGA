#!/bin/bash
#SBATCH -J HPV_DE
#SBATCH -p general              # partition/queue name
#SBATCH -t 08:00:00             # total wall time for all steps
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -A r00302
#SBATCH -o /N/scratch/stevbroo/logs/%x_%j.out
#SBATCH -e /N/scratch/stevbroo/logs/%x_%j.err

set -euo pipefail
module load r

mkdir -p logs

# Each step runs under SLURM accounting via srun
srun --exclusive -c "${SLURM_CPUS_PER_TASK}" Rscript --vanilla 01_pull_data.R
srun --exclusive -c "${SLURM_CPUS_PER_TASK}" Rscript --vanilla 02_Analyze_Depmap.R
srun --exclusive -c "${SLURM_CPUS_PER_TASK}" Rscript --vanilla 03_Analyze_TCGA_CESC.R
srun --exclusive -c "${SLURM_CPUS_PER_TASK}" Rscript --vanilla 04_Analyze_TCGA_HNSC.R
