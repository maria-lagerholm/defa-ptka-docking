#!/bin/bash
#SBATCH -A naiss2026-4-1834-gpu
#SBATCH -p gpu
#SBATCH --gpus 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 08:00:00
#SBATCH -J haddock
#SBATCH -o haddock_%j.out
S=/nobackup/proj/disk/bykinase-peptides/personal/marlag/software
source $S/miniforge3/bin/activate
conda activate $S/haddock-env
for model in ocs90 cys90 orig; do
  haddock3 haddock_$model.cfg
done
