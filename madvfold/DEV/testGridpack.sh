#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).

# Run a MadVfold gridpack (created by madvfold/DEV/genGridpack.sh) in several
# matrix element modes and backends, with the same number of events and seed,
# then compare their timings and LHE files with vfold/myGridpackTable.py.
#
# For each mode, the gridpack is unpacked into a fresh directory <outdir>/unpack_<mode>
# (removed at the end unless -keep is given) and run with vfold/runGridpack.sh;
# its output (Events/run_01) is moved to <outdir>/<mode>. The MINT2 order of the
# events is kept in events.lhe (ENV_VFOLDTEST_NOSHUFFLE=1), so that the LHE files
# of different modes can be compared event by event.

set -e
set -o pipefail

usage() {
  echo "Usage:   $0 [-seed <iseed>] [-j <ncores>] [-nevtjob <n>] [-keep] <gridpack.tar.gz> <outdir> <nevents> <mode1> [<mode2> ...]"
  echo "         (modes: F0, F1, F2, F, Cnone, Csse4, Cavx2, C512y, C512z, Ccuda; default seed: 1001)"
  echo "Example: $0 madvfold/DEV/pptt_gridpack_F0.tar.gz madvfold/DEV/LOCALCLAUDE/gridpacks/pptt_F0 10000 F1 Cavx2"
  exit 1
}
seed=1001
ncores=
nevtjob=
keep=0
while [ "$1" != "" ]; do
  if [ "$1" == "-seed" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then seed=$2; shift 2
  elif [ "$1" == "-j" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then ncores=$2; shift 2
  elif [ "$1" == "-nevtjob" ] && [[ "$2" =~ ^(-1|[1-9][0-9]*)$ ]]; then nevtjob=$2; shift 2
  elif [ "$1" == "-keep" ]; then keep=1; shift
  elif [ "${1:0:1}" == "-" ]; then usage
  else break; fi
done
if [ "$4" == "" ] || ! [[ "$3" =~ ^[1-9][0-9]*$ ]]; then usage; fi
tarball=$(cd $(dirname $1); pwd -P)/$(basename $1)
if [ ! -f ${tarball} ]; then echo "ERROR! Gridpack ${tarball} not found"; exit 1; fi
mkdir -p $2
outdir=$(cd $2; pwd -P)
nevents=$3
shift 3
modes="$*"
for m in ${modes}; do
  case ${m} in F0|F1|F2|F|Cnone|Csse4|Cavx2|C512y|C512z|Ccuda) ;; *) echo "ERROR! Invalid mode ${m}"; usage;; esac
  if [ -e ${outdir}/${m} ]; then echo "ERROR! ${outdir}/${m} exists"; exit 1; fi
done
top=$(tar -tzf ${tarball} | awk -F/ 'NR==1{print $1}') # (not head -1: SIGPIPE fails the pipe with pipefail)
opts="-seed ${seed}"
if [ "${ncores}" != "" ]; then opts="${opts} -j ${ncores}"; fi
if [ "${nevtjob}" != "" ]; then opts="${opts} -nevtjob ${nevtjob}"; fi

export ENV_VFOLDTEST_NOSHUFFLE=1
for m in ${modes}; do
  if [ "${m:0:1}" == "C" ]; then mopts="-mode C -backend ${m:1}"; else mopts="-mode ${m}"; fi
  unp=${outdir}/unpack_${m}
  rm -rf ${unp}; mkdir -p ${unp}
  tar -C ${unp} -xzf ${tarball}
  echo "INFO: ${m}: vfold/runGridpack.sh ${mopts} ${opts} ${nevents} (in ${unp}/${top}), started $(date)"
  st=0
  # (unset all ENV_VFOLD_ variables, so that each mode uses the defaults of vfold/setupVfoldDefaults.sh)
  if ! (for v in $(env | grep -o '^ENV_VFOLD_[A-Z0-9_]*'); do unset ${v}; done; \
        setsid -w ${unp}/${top}/vfold/runGridpack.sh ${mopts} ${opts} ${nevents} < /dev/null > ${outdir}/${m}.out 2>&1); then st=1; fi
  run=$(ls -1trd ${unp}/${top}/Events/run_* 2>/dev/null | tail -1)
  if [ "${run}" != "" ]; then command mv ${run} ${outdir}/${m}; fi
  command mv ${outdir}/${m}.out ${outdir}/${m}/ 2>/dev/null || true
  echo "INFO: ${m}: $(grep -h -E '^ELAPSED|^STATUS' ${outdir}/${m}/GRIDPACKLOG.txt 2>/dev/null | tr '\n' ' ')"
  if [ "${keep}" == "0" ]; then rm -rf ${unp}; fi
  if [ "${st}" != "0" ]; then echo "ERROR! ${m} failed, see ${outdir}/${m}"; exit 1; fi
done

# The timing tables and LHE comparison (the table script is in the vfold directory of the codegen overlay)
tbl=$(cd $(dirname $0)/../overlay_test/Template/NLO/vfold; pwd -P)/myGridpackTable.py
python3 ${tbl} $(for m in ${modes}; do echo ${outdir}/${m}; done) | tee ${outdir}/gridpackTable_$(echo ${modes} | tr ' ' '_').txt
