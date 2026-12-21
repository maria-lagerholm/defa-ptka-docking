#!/bin/bash
#SBATCH -t 1:00:00
#SBATCH -p gpu
#SBATCH --gpus=1
#SBATCH -n 1
#SBATCH -c 7
# Build one docked PtkA-DefA complex for AMBER19SB as a batch job.
# A GROMACS tool run under srun ends the step, so the build is a job and not an srun command.
# Submit with:  sbatch -A ACCOUNT --export=ALL,ROOT=$ROOT -J NAME prep_job_amber.sh NAME
NAME=$1
C=$ROOT/AMBER19SB/complexes
cd $C/$NAME || exit 1
ml purge > /dev/null 2>&1
ml GPU/GROMACS/2026.3-gcccuda-2026.03-cu13.0-es
GMX=gmx_mpi
set -e
# six questions, one per histidine, in the order A90 A122 A222 B9 B132 B136
# A90, A122, A222, B9 and B136 are neutral HIE, B132 is HIP
# amber19sb asks nothing about the termini and builds NH3+ and COO-
$GMX pdb2gmx -f complex.pdb -o complex.gro -p topol.top -ff amber19sb -water opc -ignh -his <<< $'1\n1\n1\n1\n2\n1'
$GMX editconf -f complex.gro -o box.gro -c -d 1.5 -bt dodecahedron
$GMX solvate -cp box.gro -cs tip4p.gro -o solv.gro -p topol.top
$GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
$GMX genion -s ions.tpr -o ions.gro -p topol.top -pname K -nname CL -neutral -conc 0.15 -seed 173529 <<< SOL
$GMX grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr
echo "PREP OK $NAME, atoms: $(head -2 ions.gro | tail -1)"
