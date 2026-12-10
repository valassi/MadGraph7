#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
# Step 19b: run a gridpack with the pyAmpliCol virtuals (mode VP,
# see madvfold/pyamplicol/README.md): the runs VS (the reference, MadLoop),
# VP (pyAmpliCol, one point per call), VPb1 (batched over the kpoints, one point per call)
# and VPb (batched, chunks of ENV_VFOLD_PYAC_CHUNK points, default 64), all in the C mode
# of the node, via testGridpack.sh; then the timing table of the virtuals.
# Usage: runVirtGridpackPyac.sh <node: GOLD|CUDA|LOCAL> <gridpack.tar.gz> <outdir> <nevents> [testGridpack options]
# Example: runVirtGridpackPyac.sh GOLD madvfold/pyamplicol/gridpacks/ppttjj_18v_pyac_gridpack_f841.tar.gz \
#            /data/avalassi/NEGWGT2026/TESTGP7/ppttjj_pyac_GOLD_j1/f841 1000 -j 1 -kbatch 64
# Environment: MODES (default "VP VPb1 VPb"), NOVS=1 (no VS run), HELSUM=1 (also VPb with the exact helicity sum),
# VEC (CUDA: the GPU vecsize, default 512, mode Ccuda512 as in the CUDA columns of the paper tables; plain Ccuda is 32)
set -o pipefail
node=$1; gp=$2; outdir=$3; nevt=$4; shift 4 2>/dev/null
[ "$nevt" != "" ] || { sed -n '2,/^set -o/p' $0 | grep '^#'; exit 1; }
[[ " $* " == *" -j "* ]] || set -- -j 1 "$@"
PYB=$(cd $(dirname $0)/..; pwd -P); DEV=$(cd $PYB/../DEV; pwd -P)
[ -f $PYB/lib/libvfold_pyamplicol.so ] || { echo "ERROR! $PYB/lib/libvfold_pyamplicol.so not found"; exit 1; }
JEMALLOC=/cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2
[ -f $JEMALLOC ] || { echo "ERROR! $JEMALLOC not found"; exit 1; }
[ -f "$gp" ] || { echo "ERROR! gridpack $gp not found"; exit 1; }
python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 12) else 1)' || { echo "ERROR! python3 >= 3.12 is needed in the PATH (MG7)"; exit 1; }
case $node in
  GOLD) mode=C512z;;
  CUDA) vec=${VEC:-512}; [[ "$vec" =~ ^[0-9]+$ ]] || { echo "ERROR! VEC=$VEC"; exit 1; }; mode=Ccuda$vec;;
  LOCAL) mode=Cavx2;;
  *) echo "ERROR! node must be GOLD, CUDA or LOCAL"; exit 1;;
esac
modes=${MODES:-VP VPb1 VPb}
for m in $modes; do [ $m == VP ] || [ $m == VPb1 ] || [ $m == VPb ] || { echo "ERROR! mode $m (VP, VPb1 or VPb)"; exit 1; }; done
mkdir -p $outdir || exit 1; outdir=$(cd $outdir; pwd -P)
log=$outdir/runVirtGridpackPyac.log
{ echo "== $(date) $(hostname -s) node=$node mode=$mode modes=VS $modes helsum=${HELSUM:-0} nevents=$nevt options=$*"; grep -m1 'model name' /proc/cpuinfo; echo "gridpack $gp"; } | tee -a $log
unset ENV_VFOLD_VIRT_MODE ENV_VFOLD_VNINJA_BACKEND ENV_VFOLD_MADLOOP_BACKEND ENV_VFOLD_VNINJA_MICACHE ENV_VFOLD_MADLOOP_SIMD ENV_VFOLD_PYAC_HELSUM
VP="ENV_VFOLD_PYAC_BASE=$PYB LD_PRELOAD=$JEMALLOC MALLOC_CONF=dss:disabled"
tags=
run(){ tag=$1; shift; echo "---- $tag ($(date)): $*" | tee -a $log
  env "$@" $DEV/testGridpack.sh $TGOPTS $gp $outdir/$tag $nevt $mode 2>&1 | tee -a $log || exit 1; tags="$tags $tag"; }
TGOPTS="$*"
[ "$NOVS" == 1 ] || run VS ENV_VFOLD_VIRT_MODE=VS
for m in $modes; do run $m ENV_VFOLD_VIRT_MODE=$m $VP; done
[ "$HELSUM" == 1 ] && run VPb_helsum ENV_VFOLD_VIRT_MODE=VPb ENV_VFOLD_PYAC_HELSUM=1 $VP
for t in $tags; do echo "$t: $(grep -h -m1 -E 'MadVfold: VPb' $outdir/$t/$mode/P*/GF*/log_MINT2.txt 2>/dev/null | head -1)"; done | tee -a $log
# myGridpackTable.py of overlay_test (step 19b: it labels the VP columns)
tbl=$PYB/../overlay_test/Template/NLO/vfold/myGridpackTable.py
echo "---- table: the columns are, in this order:$tags" | tee $outdir/table_virt.txt
python3 $tbl $(for t in $tags; do echo $outdir/$t/$mode; done) 2>&1 | tee -a $outdir/table_virt.txt
echo "== done $(date)" | tee -a $log
