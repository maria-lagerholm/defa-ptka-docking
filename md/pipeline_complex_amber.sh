#!/bin/bash
#SBATCH -t 24:00:00
#SBATCH -p gpu
#SBATCH --gpus=1
#SBATCH -n 1
#SBATCH -c 7
# Minimisation, equilibration, 100 ns of a docked PtkA-DefA complex, then the interface analysis.
# Submit with:  sbatch -A YOUR_GPU_ACCOUNT --export=ALL,ROOT=$ROOT -J NAME ../pipeline_complex_amber.sh NAME
# A step whose result file exists is skipped, so the job can be submitted again safely.
NAME=$1
C=$ROOT/AMBER19SB/complexes
cd $C/$NAME || exit 1
ml purge > /dev/null 2>&1
ml GPU/GROMACS/2026.3-gcccuda-2026.03-cu13.0-es
GMX=gmx_mpi
MDRUN='srun gmx_mpi mdrun'
STATUS=pipeline_status.txt
say()  { echo "$(date '+%F %T')  $*" | tee -a $STATUS; }
fail() { say "FAILED: $*"; exit 1; }
say "job $SLURM_JOB_ID started on $(hostname) for $NAME"

if [ ! -f em.gro ]; then $MDRUN -v -deffnm em || fail "energy minimisation"; fi
[ -f em.gro ] || fail "em.gro missing"
say "minimisation done: $(grep 'converged to Fmax' em.log | tail -1)"

if [ ! -f nvt.gro ]; then
  [ -f nvt.tpr ] || $GMX grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr || fail "grompp nvt"
  $MDRUN -v -deffnm nvt -cpi nvt.cpt || fail "nvt"
fi
say "nvt done"

if [ ! -f npt.gro ]; then
  [ -f npt.tpr ] || $GMX grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr || fail "grompp npt"
  $MDRUN -v -deffnm npt -cpi npt.cpt || fail "npt"
fi
say "npt done"

if [ ! -f md.gro ]; then
  [ -f md.tpr ] || $GMX grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr || fail "grompp md"
  $MDRUN -v -deffnm md -cpi md.cpt -maxh 22
fi
if [ ! -f md.gro ]; then
  n=$(cat .resubmits 2>/dev/null || echo 0)
  if [ -f md.cpt ] && [ "$n" -lt 3 ]; then
    echo $((n + 1)) > .resubmits
    say "100 ns not reached; submitting again (continuation $((n + 1)))"
    sbatch -A $SLURM_JOB_ACCOUNT --export=ALL -J "$SLURM_JOB_NAME" $C/pipeline_complex_amber.sh $NAME
    exit 0
  fi
  fail "production run did not finish"
fi
say "production done"

mkdir -p analysis
A=analysis
try() { "$@" || say "analysis command failed: $*"; }
[ -f $A/index.ndx ]   || echo q | $GMX make_ndx -f md.tpr -o $A/index.ndx
[ -f $A/protein.tpr ] || echo Protein | $GMX convert-tpr -s md.tpr -n $A/index.ndx -o $A/protein.tpr
[ -f $A/md_center.xtc ] || printf "Protein\nProtein\n" | $GMX trjconv -s md.tpr -f md.xtc -o $A/md_center.xtc -pbc mol -center -ur compact
[ -f $A/md_center.xtc ] || fail "md_center.xtc missing"
[ -f $A/chains.ndx ] || $GMX select -s $A/protein.tpr -on $A/chains.ndx -select '"PtkA" resid 1 to 232' '"DefA" resid 233 to 392' '"PtkA_CA" resid 1 to 232 and name CA' '"DefA_CA" resid 233 to 392 and name CA'
[ -f $A/numcont.xvg ] || printf "PtkA\nDefA\n" | $GMX mindist -s $A/protein.tpr -f $A/md_center.xtc -n $A/chains.ndx -od $A/mindist_AB.xvg -on $A/numcont.xvg -d 0.4 -tu ns
[ -f $A/defa_on_ptka.xvg ] || printf "PtkA_CA\nDefA_CA\n" | $GMX rms -s $A/protein.tpr -f $A/md_center.xtc -n $A/chains.ndx -o $A/defa_on_ptka.xvg -tu ns
[ -f $A/rmsd.xvg ] || printf "Backbone\nBackbone\n" | $GMX rms -s $A/protein.tpr -f $A/md_center.xtc -o $A/rmsd.xvg -tu ns
[ -f $A/gyrate.xvg ] || echo Protein | $GMX gyrate -s $A/protein.tpr -f $A/md_center.xtc -o $A/gyrate.xvg
[ -f $A/rmsf.xvg ] || echo C-alpha | $GMX rmsf -s $A/protein.tpr -f $A/md_center.xtc -o $A/rmsf.xvg -res
[ -f $A/mindist_pbc.xvg ] || ( echo Protein | $GMX mindist -s md.tpr -f md.xtc -pi -od $A/mindist_pbc.xvg > $A/mindist_pbc.log 2>&1 )
[ -f $A/movie.xtc ] || echo Protein | $GMX trjconv -s $A/protein.tpr -f $A/md_center.xtc -o $A/movie.xtc -dt 1000
rm -f \#*\# $A/\#*\#
say "PIPELINE FINISHED for $NAME"
