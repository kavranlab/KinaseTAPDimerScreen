#!/bin/bash -l
#SBATCH --job-name=KinasePairGen
#SBATCH --time=20:00:0
#SBATCH --array=0-1846
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --partition=shared
#SBATCH --output ExtraInfo/LogFiles/PairGenSLURM/PairGen-%a.log


module load anaconda
conda activate with-pymol
python Scripts/pairGenWrapperRF.py $SLURM_ARRAY_TASK_ID
conda deactivate
