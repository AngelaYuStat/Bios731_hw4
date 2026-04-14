#!/bin/bash
#SBATCH --job-name=bios731_n10000
#SBATCH --output=/sulab/users/zyu262/Thesis/code/simulation/HW4/outs/gen_%A_%a.out
#SBATCH --error=/sulab/users/zyu262/Thesis/code/simulation/HW4/outs/gen_%A_%a.err
#SBATCH --array=1-500
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --partition=su_lab

source /sulab/users/zyu262/miniconda3/etc/profile.d/conda.sh
conda activate r45
/sulab/users/zyu262/miniconda3/envs/r45/bin/Rscript \
 /sulab/users/zyu262/Thesis/code/simulation/HW4/scripts/run_sim.R ${SLURM_ARRAY_TASK_ID} 10000