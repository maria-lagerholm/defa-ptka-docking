#!/bin/bash
#SBATCH -A naiss2026-4-1834-gpu
#SBATCH -p gpu
#SBATCH --gpus 1
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -o boltz_%x_%j.out
set -e

SOFTWARE=/nobackup/proj/disk/bykinase-peptides/personal/marlag/software
WORK=/nobackup/proj/disk/bykinase-peptides/personal/marlag/defa-ptka/holo
NAME=$1
SEED=$2
set --

source $SOFTWARE/miniforge3/bin/activate
conda activate $SOFTWARE/boltz-env

boltz predict $WORK/$NAME \
  --out_dir $WORK/out_${NAME}_s${SEED} \
  --cache $SOFTWARE/boltz-cache \
  --seed $SEED \
  --diffusion_samples 5 \
  --recycling_steps 10 \
  --use_msa_server \
  --use_potentials \
  --output_format pdb \
  --no_kernels \
  --num_workers 0
