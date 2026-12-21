#!/bin/bash
# Box, solvate, add ions and minimise the already built AMBER19SB topology.
# pdb2gmx is run on its own by prep_complex_amber.sh, because it ends the srun step.
NAME=$1
C=$ROOT/AMBER19SB/complexes
GMX=${GMX:-gmx_mpi}
cd $C/$NAME || exit 1
set -e
$GMX editconf -f complex.gro -o box.gro -c -d 1.5 -bt dodecahedron
$GMX solvate -cp box.gro -cs tip4p.gro -o solv.gro -p topol.top
$GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
$GMX genion -s ions.tpr -o ions.gro -p topol.top -pname K -nname CL -neutral -conc 0.15 -seed 173529 <<< SOL
$GMX grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr
