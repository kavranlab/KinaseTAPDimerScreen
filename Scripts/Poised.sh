#!/bin/bash -l
#SBATCH --job-name=PoisedKinase
#SBATCH --time=4:00:00
#SBATCH --array=0-8150
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=shared
#SBATCH --output ExtraInfo/LogFiles/PoisedSLURM/Poised-%a.log


module load anaconda
conda activate kinase
python Scripts/poisedRF.py $SLURM_ARRAY_TASK_ID
conda deactivate