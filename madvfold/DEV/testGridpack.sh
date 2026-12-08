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
# of different modes can be compared event by event. The variables that depend on
# the mode (ENV_VFOLD_ME_MODE, ENV_VFOLD_CUDACPP_BACKEND, ENV_VFOLD_VECSIZE_USED
# and ENV_VFOLD_MG7BORNNOOPT) are unset and set for each mode; all the other
# variables set in the environment (e.g. ENV_VFOLD_KPOINT_BATCH) are used in all
# modes, the others take the defaults of vfold/setupVfoldDefaults.sh.
#
# Mode F1u (step 16w) is F1 with ENV_VFOLD_MG7BORNNOOPT=1, i.e. without the
# MadGraph7 Born amplitude cache, as F1 in mg5amcnlo (it gives the same events
# as F1, and its timings are in the same table).
#
# The output of this script (with its command line) is also written to
# <outdir>/testGridpack.log (appended, if it exists).
#
# With -channels (step 17h), only the MINT2 jobs of the given channels are run
# (e.g. -channels "P0_gg_ttxgg/GF63.0 P0_ug_ttxug/GF14.0"): the grids of all
# the other channels are removed from vfold/gridpack/grids of each unpacked
# gridpack, and MG5aMC in -o mode keeps only the jobs with a res_1.dat. The
# <nevents> events are then shared among the given channels only, in
# proportion to their ABS integrals, and the cross section is theirs only.
#
# While each mode runs, madvfold/DEV/clockSampler.sh (step 18q) logs the CPU
# clock and the load of the node every 5 seconds in <outdir>/<mode>/clock.log,
# and a summary CLOCK line is printed after the mode (to tell node effects,
# e.g. a lower turbo clock or other load, from code effects).

set -e
set -o pipefail

usage() {
  echo "Usage:   $0 [-seed <iseed>] [-j <ncores>] [-nevtjob <n>] [-kbatch <n>] [-channels \"<P>/GF<c> ...\"] [-keep] <gridpack.tar.gz> <outdir> <nevents> <mode1> [<mode2> ...]"
  echo "         (modes: F0, F1, F1u, F2, F, Cnone, Csse4, Cavx2, C512y, C512z, Ccuda, or Ccuda<vecsize> e.g. Ccuda512; default seed: 1001)"
  echo "         (-kbatch: ENV_VFOLD_KPOINT_BATCH for all modes [default: that of the environment, else that of vfold/setupVfoldDefaults.sh])"
  echo "         (-channels: run only the MINT2 jobs of these channels, e.g. \"P0_gg_ttxgg/GF63.0 P0_ug_ttxug/GF14.0\" [default: all channels])"
  echo "Example: $0 madvfold/DEV/pptt_gridpack_F0_f841.tar.gz madvfold/DEV/LOCALCLAUDE/gridpacks/pptt_F0_f841 10000 F1 Cavx2"
  exit 1
}
cmdline="$0 $*"
seed=1001
ncores=
nevtjob=
kbatch=
keep=0
channels=
while [ "$1" != "" ]; do
  if [ "$1" == "-seed" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then seed=$2; shift 2
  elif [ "$1" == "-j" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then ncores=$2; shift 2
  elif [ "$1" == "-nevtjob" ] && [[ "$2" =~ ^(-1|[1-9][0-9]*)$ ]]; then nevtjob=$2; shift 2
  elif [ "$1" == "-kbatch" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then kbatch=$2; shift 2
  elif [ "$1" == "-channels" ] && [ "$2" != "" ]; then channels=$2; shift 2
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
# Also write the output of this script to <outdir>/testGridpack.log (after the checks of the arguments)
exec > >(tee -a ${outdir}/testGridpack.log) 2>&1
echo "INFO: ${cmdline}"
echo "INFO: started $(date) on $(hostname)"
for m in ${modes}; do
  if ! [[ "${m}" =~ ^(F0|F1|F1u|F2|F|Cnone|Csse4|Cavx2|C512y|C512z|Ccuda[0-9]*)$ ]]; then echo "ERROR! Invalid mode ${m}"; usage; fi
  if [ -e ${outdir}/${m} ]; then echo "ERROR! ${outdir}/${m} exists"; exit 1; fi
done
if ! top=$(tar -tzf ${tarball} | awk -F/ 'NR==1{print $1}'); then # (not head -1: SIGPIPE fails the pipe with pipefail)
  echo "ERROR! The gridpack ${tarball} could not be read"; exit 1
fi
# The channels must be in the grids of the gridpack
if [ "${channels}" != "" ]; then
  gplist=$(tar -tzf ${tarball} | sed -n "s|^${top}/vfold/gridpack/grids/\(P[^/]*/GF[^/]*\)/res_1.dat$|\1|p")
  for c in ${channels}; do
    if ! echo "${gplist}" | grep -qx "${c}"; then echo "ERROR! Channel ${c} is not in the grids of ${tarball}"; exit 1; fi
  done
  echo "INFO: only the channels ${channels}"
fi
opts="-seed ${seed}"
if [ "${ncores}" != "" ]; then opts="${opts} -j ${ncores}"; fi
if [ "${nevtjob}" != "" ]; then opts="${opts} -nevtjob ${nevtjob}"; fi
if [ "${kbatch}" != "" ]; then opts="${opts} -kbatch ${kbatch}"; fi

export ENV_VFOLDTEST_NOSHUFFLE=1
clk=$(cd $(dirname $0); pwd -P)/clockSampler.sh
cpid=
trap 'if [ "${cpid}" != "" ]; then kill ${cpid} 2>/dev/null; fi' EXIT
for m in ${modes}; do
  if [[ "${m}" =~ ^Ccuda([0-9]+)$ ]]; then mopts="-mode C -backend cuda -vecsize ${BASH_REMATCH[1]}"
  elif [ "${m:0:1}" == "C" ]; then mopts="-mode C -backend ${m:1}"
  elif [ "${m}" == "F1u" ]; then mopts="-mode F1"
  else mopts="-mode ${m}"; fi
  unp=${outdir}/unpack_${m}
  rm -rf ${unp}; mkdir -p ${unp}
  # (an explicit error if the unpack fails, e.g. tar cannot set the time of the symlinks whose
  # target is not yet unpacked, on a sshfs file system: use an <outdir> on a local disk)
  if ! tar -C ${unp} -xzf ${tarball}; then
    echo "ERROR! ${m}: the gridpack could not be unpacked in ${unp} (on a sshfs file system? use a local <outdir>)"; exit 1
  fi
  # With -channels, keep only the grids of those channels (runGridpack.sh copies those it finds)
  if [ "${channels}" != "" ]; then
    for pgf in $(cd ${unp}/${top}/vfold/gridpack/grids; ls -d P*/GF*); do
      if ! echo " ${channels} " | grep -q " ${pgf} "; then rm -rf ${unp}/${top}/vfold/gridpack/grids/${pgf}; fi
    done
  fi
  echo "INFO: ${m}: vfold/runGridpack.sh ${mopts} ${opts} ${nevents} (in ${unp}/${top}), started $(date)"
  st=0
  rm -f ${outdir}/${m}.clock.log
  ${clk} ${outdir}/${m}.clock.log 5 & cpid=$!
  # (unset only the variables that depend on the mode: the other ENV_VFOLD_ variables of the environment are
  # used in all modes, the others take the defaults of vfold/setupVfoldDefaults.sh)
  if ! (unset ENV_VFOLD_ME_MODE ENV_VFOLD_CUDACPP_BACKEND ENV_VFOLD_VECSIZE_USED ENV_VFOLD_MG7BORNNOOPT; \
        if [ "${m}" == "F1u" ]; then export ENV_VFOLD_MG7BORNNOOPT=1; fi; \
        setsid -w ${unp}/${top}/vfold/runGridpack.sh ${mopts} ${opts} ${nevents} < /dev/null > ${outdir}/${m}.out 2>&1); then st=1; fi
  run=$(ls -1trd ${unp}/${top}/Events/run_* 2>/dev/null | tail -1)
  if [ "${run}" != "" ]; then command mv ${run} ${outdir}/${m}; fi
  kill ${cpid} 2>/dev/null || true; wait ${cpid} 2>/dev/null || true; cpid=
  command mv ${outdir}/${m}.out ${outdir}/${m}/ 2>/dev/null || true
  if command mv ${outdir}/${m}.clock.log ${outdir}/${m}/clock.log 2>/dev/null; then
    echo "INFO: ${m}: $(${clk} -summary ${outdir}/${m}/clock.log)"
  else
    echo "INFO: ${m}: $(${clk} -summary ${outdir}/${m}.clock.log)"
  fi
  echo "INFO: ${m}: $(grep -h -E '^ELAPSED|^STATUS' ${outdir}/${m}/GRIDPACKLOG.txt 2>/dev/null | tr '\n' ' ')"
  if [ "${keep}" == "0" ]; then rm -rf ${unp}; fi
  if [ "${st}" != "0" ]; then echo "ERROR! ${m} failed, see ${outdir}/${m}"; exit 1; fi
done

# The timing tables and LHE comparison (the table script is in the vfold directory of the codegen overlay)
tbl=$(cd $(dirname $0)/../overlay_test/Template/NLO/vfold; pwd -P)/myGridpackTable.py
python3 ${tbl} $(for m in ${modes}; do echo ${outdir}/${m}; done) | tee ${outdir}/gridpackTable_$(echo ${modes} | tr ' ' '_').txt
echo "INFO: completed $(date)"
