#!/bin/bash
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 08:00:00
#SBATCH -J analyse
#SBATCH -o analyse_%j.out
set -e
ml purge > /dev/null 2>&1
ml GROMACS/2026.3-gcc-2026.03-mpich-es
GMX=gmx_mpi
NAME=$1
C=$ROOT/CHARMM36m/complexes
A=$C/$NAME/analysis
cd $C/$NAME
rm -f $A/rmsf.xvg $A/movie.xtc

$GMX select -s $A/protein.tpr -on $A/chains.ndx \
  -select '"PtkA" resindex 1 to 232' \
           '"DefA" resindex 233 to 392' \
           '"PtkA_CA" resindex 1 to 232 and name CA' \
           '"DefA_CA" resindex 233 to 392 and name CA' \
           '"Complex" resindex 1 to 392'

echo Protein | $GMX trjconv -s md.tpr -f md.xtc -o $A/prot_whole.xtc -pbc whole

printf "PtkA\nDefA\n" | $GMX mindist -s $A/protein.tpr -f $A/prot_whole.xtc -n $A/chains.ndx \
  -od $A/mindist_AB.xvg -on $A/numcont.xvg -d 0.4 -tu ns

echo Complex | $GMX trjconv -s $A/protein.tpr -f $A/prot_whole.xtc -n $A/chains.ndx \
  -o $A/nojump.xtc -pbc nojump

printf "PtkA\nComplex\n" | $GMX trjconv -s $A/protein.tpr -f $A/nojump.xtc -n $A/chains.ndx \
  -o $A/on_ptka.xtc -center -pbc mol -ur compact

printf "PtkA_CA\nDefA_CA\n" | $GMX rms -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -o $A/defa_on_ptka.xvg -tu ns

printf "PtkA_CA\nPtkA_CA\n" | $GMX rms -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -o $A/ptka_fold.xvg -tu ns

printf "DefA_CA\nDefA_CA\n" | $GMX rms -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -o $A/defa_fold.xvg -tu ns

echo Complex | $GMX gyrate -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -o $A/gyrate_complex.xvg

echo Complex | $GMX mindist -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -pi -od $A/mindist_pbc_complex.xvg -tu ns

echo C-alpha | $GMX rmsf -s $A/protein.tpr -f $A/on_ptka.xtc -o $A/rmsf.xvg -res

echo Complex | $GMX trjconv -s $A/protein.tpr -f $A/on_ptka.xtc -n $A/chains.ndx \
  -o $A/movie.xtc -dt 1000

rm -f $A/prot_whole.xtc $A/nojump.xtc
echo "ANALYSIS DONE $NAME"
