#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Generate the pyAmpliCol artifacts of all (or some) P directories of a process directory
# (or unpacked gridpack): for each P directory, the process of its MadLoop V directory
# (loop_matrix.f, legs in the MadLoop order), translated to the particle names of
# pyAmpliCol's loop_sm, generated into ../artifacts/<P dir without P<n>_>, then
# vfold_pyac.txt (mkPyacInfo.py, from the P directory's MadLoop5_resources/HelConfigs.dat).
# Existing artifacts are skipped (delete them to regenerate).
#
# Usage: genArtifacts.sh [-r restriction] [-c cores] <process dir> [P directories...]
#   -r: the loop_sm restriction (default vfold_wt0: restrict_default with the top width 0,
#       as the param_card of ppttjj; use 'default' for eemumubbg, whose param_card has WT=1.4915)
#   -c: the cores of the generation (pyAmpliCol --cores, default: all)
# Example: genArtifacts.sh ../DEV/ppttjj_vfgen_18o_LOCALCLAUDE_gridpack_Cavx2_f841_pyac
# Example: genArtifacts.sh -r default ../DEV/eemumubbg_vfgen
# Memory: ~1 GB per process for ppttjj (also g g > t t~ g g); on a small node (aicoral92, 6 GB)
# use '-c 2' and MAXRSS_KB=2500000 (bin/genWatch.sh kills a generation above that resident memory).

set -o pipefail
REST=vfold_wt0; CORES=
while [ "${1:0:1}" == "-" ]; do
  if [ "$1" == "-r" ]; then REST=$2; shift 2
  elif [ "$1" == "-c" ]; then CORES="--cores $2"; shift 2
  else echo "Usage: $0 [-r restriction] [-c cores] <process dir> [P directories...]"; exit 1; fi
done
if [ "$1" == "" ]; then echo "Usage: $0 [-r restriction] [-c cores] <process dir> [P directories...]"; exit 1; fi
PROCDIR=$(cd $1 && pwd); shift
Y=$(cd $(dirname $0)/.. && pwd)
export MALLOC_CONF=dss:disabled LD_PRELOAD=/cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2
export TMPDIR=${TMPDIR:-/tmp}
PDIRS="$*"
mkdir -p $Y/artifacts || exit 1
if [ "$PDIRS" == "" ]; then PDIRS=$(cd $PROCDIR/SubProcesses && ls -d P*_* | tr '\n' ' '); fi

# MG5 particle name -> (pyAmpliCol loop_sm name, PDG id)
pyname(){ case $1 in g) echo G;; mu-) echo m-;; mu+) echo m+;; *) echo $1;; esac; }
pdgid(){ case $1 in g) echo 21;; d) echo 1;; d~) echo -1;; u) echo 2;; u~) echo -2;; s) echo 3;; s~) echo -3;;
  c) echo 4;; c~) echo -4;; b) echo 5;; b~) echo -5;; t) echo 6;; t~) echo -6;; e-) echo 11;; e+) echo -11;;
  mu-) echo 13;; mu+) echo -13;; a) echo 22;; z) echo 23;; h) echo 25;; *) echo "ERROR! unknown particle $1" >&2; exit 1;; esac; }

for P in $PDIRS; do
  V=$(ls -d $PROCDIR/SubProcesses/$P/V0_* | head -1)
  # e.g. "C     Process: g g > t t~ g g [ all = QCD QED ] QCD^2=10 QED^2=0"
  proc=$(grep -m1 -i -E '^C +Process:' $V/loop_matrix.f | sed -e 's/^C *Process: *//' -e 's/ *\[.*$//')
  name=${P#P*_}
  art=$Y/artifacts/$name
  if [ -f $art/vfold_pyac.txt ]; then echo "== $P: $art exists, skipped"; continue; fi
  pyproc=""; pdgs=""
  for t in $proc; do
    if [ "$t" == ">" ]; then pyproc="$pyproc >"; continue; fi
    pyproc="$pyproc $(pyname $t)"; pdgs="$pdgs $(pdgid $t)"
  done
  echo "== $P: '$proc' -> '${pyproc# } [virt=QCD]' (legs${pdgs}) into $art ($(date))"
  # MAXRSS_KB set (e.g. 2500000 on aicoral92): kill the generation if it uses more memory (bin/genWatch.sh)
  WATCH=; [ "${MAXRSS_KB}" != "" ] && WATCH=$Y/bin/genWatch.sh
  if ! ( time $WATCH $Y/venv/bin/pyamplicol generate "${pyproc# } [virt=QCD]" $art --model loop_sm --restriction $REST $CORES --progress log < /dev/null ) > $Y/artifacts/gen_$name.log 2>&1; then
    echo "   FAILED (see $Y/artifacts/gen_$name.log): $(grep -E 'WATCHDOG|ERROR' $Y/artifacts/gen_$name.log | tail -2 | tr '\n' ' ')"
    rm -rf $art; continue
  fi
  if [ ! -f $art/artifact.json ]; then echo "   FAILED: no $art/artifact.json (see $Y/artifacts/gen_$name.log)"; rm -rf $art; continue; fi
  echo "   $(grep -E 'generation time|peak RAM|WATCHDOG' $Y/artifacts/gen_$name.log | tr -s ' ' | tr '\n' ' ')"
  $Y/venv/bin/python $Y/bin/mkPyacInfo.py $art $PROCDIR/SubProcesses/$P/MadLoop5_resources/HelConfigs.dat "${pdgs# }" || { echo "   FAILED: mkPyacInfo.py"; rm -f $art/vfold_pyac.txt; }
done
echo "ALL DONE ($(date))"
