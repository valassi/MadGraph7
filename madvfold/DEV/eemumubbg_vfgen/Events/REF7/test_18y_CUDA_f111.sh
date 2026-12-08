#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Step 18y: eemumubbg timing test n200f111k512g1 (as in myStepTest.sh; Table 13
# of the paper), all with Ninja (MLReductionLib=6|7|1), for the virtual modes VS
# (F1 and C), VNsym, VL and VMsym (C), on itscrd90 (CUDA): best C backend cuda
# (vecsize 1024), vninja and MadLoop kernels avx2.
# Usage: Events/REF7/test_18y_CUDA_f111.sh <vninja install dir>
# (the vninja install dir must contain libvninja_<backend>.so)

set -e -o pipefail

if [ "$1" == "" ] || [ "$2" != "" ]; then
  echo "Usage: $0 <vninja install dir>"; exit 1
fi
VNB=$(cd $1 && pwd)
if ! ls ${VNB}/libvninja_*.so > /dev/null 2>&1; then
  echo "ERROR! No libvninja_*.so in ${VNB}"; exit 1
fi

cd $(dirname $0)/../..
T=Events/REF7/CUDA/n200f111k512g1; mkdir -p $T
if ls -d $T/step18yV* > /dev/null 2>&1; then
  echo "ERROR! $T/step18yV* directories exist"; ls -d $T/step18yV*; exit 1
fi

export ENV_VFOLDTEST_NEVENTS=200 ENV_VFOLDTEST_FOLDING='1,1,1' ENV_VFOLD_KPOINT_BATCH=512 ENV_VFOLD_SBORN_GSCALE=1
export ENV_VFOLDTEST_MLREDUCTION=ninja
# The random numbers of the step 15c/15e tables (paper Tables 12-13): fold slots
# shared by all FKS configurations, as before step 16f (unset: one per FKS configuration)
export ENV_VFOLD_RNG_SHAREDFKS=1
# The Born-only good-helicity test of stock MadGraph7 in all modes, as before step 16m
# (unset: 0 in F0, else 1, the diagram-level test)
export ENV_VFOLD_BORN_DIAGGOODHEL=0
C="ENV_VFOLD_ME_MODE=C ENV_VFOLD_CUDACPP_BACKEND=cuda ENV_VFOLD_VECSIZE_USED=1024"

run(){ # run <dir> <env...>: one myLaunch -o run, moved to <dir>
  local d=$1; shift
  env "$@" ./vfold/myLaunch.sh -o $X 2>&1 | tee $T/log_$(basename $d)_launch.txt
  mv Events/run_01 $d
  X=-x
}
X=
run $T/step18yVSS ENV_VFOLD_VIRT_MODE=VS ENV_VFOLD_ME_MODE=F1
run $T/step18yVSCcuda1024 ENV_VFOLD_VIRT_MODE=VS $C
run $T/step18yVNsymCcuda1024 ENV_VFOLD_VIRT_MODE=VN ENV_VFOLD_VNINJA_BASE=${VNB} ENV_VFOLD_VNINJA_MICACHE=sym ENV_VFOLD_VNINJA_BACKEND=avx2 $C
run $T/step18yVLCcuda1024 ENV_VFOLD_VIRT_MODE=VL ENV_VFOLD_MADLOOP_BACKEND=avx2 $C
run $T/step18yVMsymCcuda1024 ENV_VFOLD_VIRT_MODE=VM ENV_VFOLD_VNINJA_BASE=${VNB} ENV_VFOLD_VNINJA_MICACHE=sym ENV_VFOLD_VNINJA_BACKEND=avx2 ENV_VFOLD_MADLOOP_BACKEND=avx2 $C
echo "ALL DONE"
