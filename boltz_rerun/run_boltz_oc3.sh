#!/bin/bash
#SBATCH -A your_account
#SBATCH -p gpu
#SBATCH --gpus 1
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 03:00:00
#SBATCH -J boltz_oc3
#SBATCH -o boltz_oc3_%j.out
source /nobackup/proj/disk/your_project/software/miniforge3/bin/activate
conda activate /nobackup/proj/disk/your_project/software/boltz-env
python3 /nobackup/proj/disk/your_project/defa-ptka/cluster_dock/make_oc3.py /nobackup/proj/disk/your_project/software/boltz-cache
boltz predict inputs_oc3 --out_dir results_oc3 --cache /nobackup/proj/disk/your_project/software/boltz-cache --use_msa_server --diffusion_samples 5 --recycling_steps 10 --use_potentials --output_format pdb --no_kernels --num_workers 0
