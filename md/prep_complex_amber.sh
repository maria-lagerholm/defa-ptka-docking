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
# chain A is PtkA, histidines 90, 122 and 222 neutral HIE, then NH3+ and COO-
# chain B is DefA, His9 HIE, His132 HIP, His136 HIE, then NH3+ and COO-
printf "1\n1\n1\n1\n0\n1\n2\n1\n1\n0\n" | $GMX pdb2gmx -f complex.pdb -o complex.gro -p topol.top -ff $FF -water $WATER -ignh -his -ter
echo "--- histidines as built ---"
grep -E 'HI[DEP]' complex.gro | awk '{print $1}' | sort -u
$GMX editconf -f complex.gro -o box.gro -c -d 1.5 -bt dodecahedron
$GMX solvate -cp box.gro -cs tip4p.gro -o solv.gro -p topol.top
$GMX grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
echo SOL | $GMX genion -s ions.tpr -o ions.gro -p topol.top -pname K -nname CL -neutral -conc 0.15 -seed 173529
$GMX grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr
echo "PREP OK $NAME, atoms: $(head -2 ions.gro | tail -1)"
