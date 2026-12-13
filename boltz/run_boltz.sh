#!/bin/bash
#SBATCH -A your_account
#SBATCH -p gpu
#SBATCH --gpus 1
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -J boltz
#SBATCH -o boltz_%j.out
set -e

SOFTWARE=/nobackup/proj/disk/your_project/software
WORK=/nobackup/proj/disk/your_project/defa-ptka/cluster_dock
CACHE=$SOFTWARE/boltz-cache
INPUTS=$WORK/boltz_inputs
OUT=$WORK/boltz_results
SEED=1

source $SOFTWARE/miniforge3/bin/activate
conda activate $SOFTWARE/boltz-env

python3 $WORK/make_oc3.py $CACHE

rm -rf $INPUTS $OUT
mkdir $INPUTS
cp $WORK/ptka_defa.yaml $INPUTS
cp $WORK/ptka_defa_adp_mg.yaml $INPUTS
cp $WORK/ptka_defa_ocs90.yaml $INPUTS
cp $WORK/ptka_defa_ocs90_adp_mg.yaml $INPUTS

boltz predict $INPUTS \
  --out_dir $OUT \
  --cache $CACHE \
  --seed $SEED \
  --use_msa_server \
  --diffusion_samples 10 \
  --recycling_steps 10 \
  --use_potentials \
  --output_format pdb \
  --no_kernels \
  --num_workers 0
