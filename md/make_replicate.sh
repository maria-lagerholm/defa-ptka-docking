#!/bin/bash
# Make a replicate of a finished complex run that differs only in the starting velocities.
# Use:  bash make_replicate.sh cplx_boltz 2 220231
# It copies the built and minimised system, then puts a new seed in nvt.mdp and md.mdp.
# Submit it afterwards like any other run:
#   sbatch -A YOUR_GPU_ACCOUNT --export=ALL,ROOT=$ROOT -J NAME_rN ../pipeline_complex.sh NAME_rN
NAME=$1
N=$2
SEED=$3
C=$ROOT/CHARMM36m/complexes
SRC=$C/$NAME
DST=$C/${NAME}_r${N}
set -e
[ -f $SRC/em.gro ] || { echo "no minimised system in $SRC"; exit 1; }
[ -d $DST ] && { echo "$DST exists already"; exit 1; }
mkdir -p $DST
cp $SRC/topol.top $SRC/em.gro $SRC/*.mdp $DST/
cp $SRC/posre*.itp $DST/ 2>/dev/null || true
cp -r $SRC/charmm36-feb2026_cgenff-5.0.ff $DST/
sed -i "s/^gen_seed.*/gen_seed = $SEED/" $DST/nvt.mdp
sed -i "s/^ld-seed.*/ld-seed = $SEED/" $DST/nvt.mdp
sed -i "s/^ld-seed.*/ld-seed = $SEED/" $DST/npt.mdp
sed -i "s/^ld-seed.*/ld-seed = $SEED/" $DST/md.mdp
echo "replicate ${NAME}_r${N} ready, seed $SEED"
grep -H -e gen_seed -e ld-seed $DST/nvt.mdp $DST/md.mdp
