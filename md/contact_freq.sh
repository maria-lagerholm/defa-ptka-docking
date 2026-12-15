#!/bin/bash
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 02:00:00
#SBATCH -J contfreq
#SBATCH -o contfreq_%j.out
# For every frame, list the PtkA atoms within 0.4 nm of DefA, and dump one frame as a
# reference so each atom can be read back to its residue.
# Use:  sbatch --export=ALL,ROOT=$ROOT contact_freq.sh NAME [NAME ...]
set -e
ml purge > /dev/null 2>&1
ml GROMACS/2026.3-gcc-2026.03-mpich-es
GMX=gmx_mpi
C=$ROOT/CHARMM36m/complexes
for NAME in "$@"; do
  A=$C/$NAME/analysis
  cd $C/$NAME
  echo "=== $NAME"
  echo Complex | $GMX trjconv -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
    -o $A/frame0.pdb -dump 0
  $GMX select -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx -dt 100 \
    -select 'group "PtkA" and within 0.4 of group "DefA"' -oi $A/contact_atoms.dat
  $GMX select -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx -dt 100 \
    -select 'group "DefA" and within 0.4 of group "PtkA"' -oi $A/contact_atoms_defa.dat
done
echo "CONTACT FREQUENCY DONE"
