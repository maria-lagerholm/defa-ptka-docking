#!/bin/bash
# Build one docked PtkA-DefA complex for AMBER19SB, as prep_complex.sh does for CHARMM36m.
# Use: bash prep_complex_amber.sh NAME   (inside a GPU allocation, GROMACS module loaded)
# Set FF and WATER to the names the apo AMBER19SB runs used.
NAME=$1
C=$ROOT/AMBER19SB/complexes
GMX=${GMX:-gmx_mpi}
FF=${FF:-amber19sb}
WATER=${WATER:-opc}
cd $C/$NAME || exit 1
set -e
# same protonation as the CHARMM36m build
# six questions, one per histidine, in the order A90 A122 A222 B9 B132 B136
# A90, A122, A222, B9 and B136 are neutral HIE, B132 is HIP
# amber19sb asks nothing about the termini and builds NH3+ and COO-
$GMX pdb2gmx -f complex.pdb -o complex.gro -p topol.top -ff $FF -water $WATER -ignh -his <<< $'1\n1\n1\n1\n2\n1' || true
# pdb2gmx exits 141 under srun after it has finished, so its result is checked instead
[ -f complex.gro ] || { echo "pdb2gmx did not write complex.gro"; exit 1; }
$GMX editconf -f complex.gro -o box.gro -c -d 1.5 -bt dodecahedron
$GMX solvate -cp box.gro -cs tip4p.gro -o solv.gro -p topol.top
$GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
$GMX genion -s ions.tpr -o ions.gro -p topol.top -pname K -nname CL -neutral -conc 0.15 -seed 173529 <<< SOL
$GMX grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr
echo "PREP OK $NAME, atoms: $(head -2 ions.gro | tail -1)"
