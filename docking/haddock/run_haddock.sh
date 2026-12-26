#!/bin/bash
#SBATCH -A naiss2026-4-1834-cpu
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 24:00:00
#SBATCH -o haddock_%x_%j.out
set -e
NAME=$1
set --
source /nobackup/proj/disk/bykinase-peptides/personal/marlag/defa-ptka/haddock3-env/bin/activate
cd /nobackup/proj/disk/bykinase-peptides/personal/marlag/defa-ptka/holo/haddock
haddock3 haddock_$NAME.cfg
