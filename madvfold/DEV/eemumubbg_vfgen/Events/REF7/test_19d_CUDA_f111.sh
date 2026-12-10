#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Step 19d: eemumubbg timing test n200f111k512g1 (as in myStepTest.sh;
# Table 13 of the paper),
# all with Ninja (MLReductionLib=6|7|1), on itscrd90 (CUDA):
# best C backend cuda (vecsize 1024), vninja and MadLoop kernels avx2.
# The runs of step 18y (test_18y_CUDA_f111.sh: VS in F1 and C, VNsym, VL and
# VMsym in C), and those of the virtuals from pyAmpliCol (step 19b, see
# madvfold/pyamplicol/README.md): VP in F1 and C, VPb1 and VPb in C.
# (Regenerate the process directory as of step 19d first: LOG.txt then has the
# pyAmpliCol settings, and vfold/myLaunch.sh protects the run cards.)
# Usage: Events/REF7/test_19d_CUDA_f111.sh <vninja install dir> [pyAmpliCol dir]
# (the vninja install dir must contain libvninja_<backend>.so; the pyAmpliCol
# dir, default madvfold/pyamplicol, must contain lib/libvfold_pyamplicol.so and
# artifacts/epem_bbxmummupg: see installPyAmpliCol.sh and bin/genArtifacts.sh)

set -e -o pipefail

if [ "$1" == "" ] || [ "$3" != "" ]; then
  echo "Usage: $0 <vninja install dir> [pyAmpliCol dir]"; exit 1
fi
VNB=$(cd $1 && pwd)
if ! ls ${VNB}/libvninja_*.so > /dev/null 2>&1; then
  echo "ERROR! No libvninja_*.so in ${VNB}"; exit 1
fi
PYB=$(cd ${2:-$(dirname $0)/../../../../pyamplicol} && pwd)
if [ ! -f ${PYB}/lib/libvfold_pyamplicol.so ] || [ ! -f ${PYB}/artifacts/epem_bbxmummupg/vfold_pyac.txt ]; then
  echo "ERROR! No lib/libvfold_pyamplicol.so or no artifacts/epem_bbxmummupg in ${PYB}"; exit 1
fi
# The JIT of pyAmpliCol needs executable memory, which SELinux may deny on the heap:
# jemalloc allocates with mmap (see madvfold/pyamplicol/README.md)
JEMALLOC=/cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2
if [ ! -f ${JEMALLOC} ]; then echo "ERROR! ${JEMALLOC} not found"; exit 1; fi
VP="ENV_VFOLD_PYAC_BASE=${PYB} LD_PRELOAD=${JEMALLOC} MALLOC_CONF=dss:disabled"

cd $(dirname $0)/../..
T=Events/REF7/CUDA/n200f111k512g1; mkdir -p $T
if ls -d $T/step19dV* > /dev/null 2>&1; then
  echo "ERROR! $T/step19dV* directories exist"; ls -d $T/step19dV*; exit 1
fi
# Each run is moved from Events/run_01: a leftover Events/run_* (e.g. from a
# failed run, which stops this script) would be moved instead of the new run
if ls -d Events/run_* > /dev/null 2>&1; then
  echo "ERROR! Events/run_* exist (left over from a previous run?)"; ls -d Events/run_*; exit 1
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
run $T/step19dVSS ENV_VFOLD_VIRT_MODE=VS ENV_VFOLD_ME_MODE=F1
run $T/step19dVSCcuda1024 ENV_VFOLD_VIRT_MODE=VS $C
run $T/step19dVNsymCcuda1024 ENV_VFOLD_VIRT_MODE=VN ENV_VFOLD_VNINJA_BASE=${VNB} ENV_VFOLD_VNINJA_MICACHE=sym ENV_VFOLD_VNINJA_BACKEND=avx2 $C
run $T/step19dVLCcuda1024 ENV_VFOLD_VIRT_MODE=VL ENV_VFOLD_MADLOOP_BACKEND=avx2 $C
run $T/step19dVMsymCcuda1024 ENV_VFOLD_VIRT_MODE=VM ENV_VFOLD_VNINJA_BASE=${VNB} ENV_VFOLD_VNINJA_MICACHE=sym ENV_VFOLD_VNINJA_BACKEND=avx2 ENV_VFOLD_MADLOOP_BACKEND=avx2 $C
# The virtuals from pyAmpliCol: VP one point per call (any ME mode); VPb1 and VPb (two-walk
# ME modes only) gather the virtuals of each batch of kpoints and evaluate them one point
# per call (as mode F for the MEs) or in chunks of ENV_VFOLD_PYAC_CHUNK=64 points (as mode C)
run $T/step19dVPS ENV_VFOLD_VIRT_MODE=VP $VP ENV_VFOLD_ME_MODE=F1
run $T/step19dVPCcuda1024 ENV_VFOLD_VIRT_MODE=VP $VP $C
run $T/step19dVPb1Ccuda1024 ENV_VFOLD_VIRT_MODE=VPb1 $VP $C
run $T/step19dVPbCcuda1024 ENV_VFOLD_VIRT_MODE=VPb $VP $C
echo "ALL DONE"
