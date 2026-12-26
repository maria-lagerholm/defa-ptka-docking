#!/bin/bash
# Build one docked PtkA-DefA complex for CHARMM36m, as prep.sh does for DefA alone.
# Use: bash prep_complex.sh NAME   (inside a GPU allocation, GROMACS module loaded)
NAME=$1
C=$ROOT/CHARMM36m/complexes
GMX=${GMX:-gmx_mpi}
FF=charmm36-feb2026_cgenff-5.0
cd $C/$NAME || exit 1
set -e
# chain A is PtkA, histidines 90, 122 and 222, all neutral HSE, then NH3+ and COO-
# chain B is DefA, His9 HSE, His132 HSP, His136 HSE, as in cys90p, then NH3+ and COO-
printf "1\n1\n1\n1\n0\n1\n2\n1\n1\n0\n" | $GMX pdb2gmx -f complex.pdb -o complex.gro -p topol.top -ff $FF -water tip3p -ignh -his -ter
echo "--- histidines as built ---"
grep -E 'HIS[DEH]' complex.gro | awk '{print $1}' | sort -u
$GMX editconf -f complex.gro -o box.gro -c -d 1.5 -bt dodecahedron
$GMX solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top
$GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
echo SOL | $GMX genion -s ions.tpr -o ions.gro -p topol.top -pname K -nname CL -neutral -conc 0.15 -seed 173529
$GMX grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr
echo "PREP OK $NAME, atoms: $(head -2 ions.gro | tail -1)"
