#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Step 18u: build and run the unit test of the SIMD kernels of MadLoop (testMadLoopKernels.cc) for the given
# backends (default: avx2 and 512z, those that the CPU supports), and check that all backends give the same
# results (the same checksum). Usage: [CXX=clang++] ./runTestMadLoopKernels.sh [avx2] [512z]
set -o pipefail
here=$(cd $(dirname $0); pwd -P)
src=$here/../overlay/Template/NLO/SubProcesses
CXX=${CXX:-g++}
backends=${*:-avx2 512z}
tmp=$(mktemp -d); trap "rm -rf $tmp" EXIT
# As in makefile_fks_dir (no FMA contraction: bit-identical to the Fortran code)
$CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra -I$src $here/testMadLoopKernels.cc -o $tmp/testMadLoopKernels || { echo "ERROR! build failed"; exit 1; }
status=0; sums=
for b in $backends; do
  flag=$b; [ $b == 512z ] && flag=avx512f
  if ! grep -q -w ${flag} /proc/cpuinfo; then echo "testMadLoopKernels: backend $b skipped (not supported by this CPU)"; continue; fi
  out=$(ENV_VFOLD_MADLOOP_BACKEND=$b $tmp/testMadLoopKernels 2>&1) || status=1
  echo "$out" | grep -v "^MadVfold: MadLoop SIMD kernels"
  sums="$sums $(echo "$out" | awk '/^checksum/{print $NF}')"
done
if [ $(echo $sums | wc -w) -gt 1 ]; then
  if [ $(echo $sums | tr ' ' '\n' | sort -u | wc -l) -eq 1 ]; then echo "all backends: the same results"; else echo "ERROR! the backends give different results:$sums"; status=1; fi
fi
[ $status == 0 ] && echo "testMadLoopKernels: OK" || echo "testMadLoopKernels: FAILED"
exit $status
