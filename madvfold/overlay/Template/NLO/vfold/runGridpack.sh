#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).

# Generate NLO events from a MadVfold gridpack, i.e. an unpacked tarball
# created by madvfold/DEV/genGridpack.sh (step 16c).
#
# MG5aMC/MadGraph7 have no gridpack mode at NLO (unlike at LO): a gridpack is a
# process directory where MINT0 (grid setup) and MINT1 (upper envelope) have been
# run once, with nevents=0 and an explicit req_acc in the run_card. This script
# runs the MINT2 step (event generation) only, with 'bin/generate_events -o',
# from these MINT0/MINT1 grids (saved in vfold/gridpack/grids and restored before
# each run, so that a gridpack can be run several times), without recompiling (-x).
#
# The matrix element mode (F0, F1, F2, F or C) and the cudacpp backend in mode C
# are chosen at runtime (environment variables read by the vfold code), so the
# same binaries and cudacpp libraries of the gridpack can be used in any mode,
# independently of the mode used to create the gridpack. The other ENV_VFOLD_*
# variables take the values of vfold/setupVfoldDefaults.sh, unless already set.
#
# The output is in Events/run_xx (events.lhe.gz, the log GRIDPACKLOG.txt, the
# MINT2 logs P*/GF*/log_MINT2.txt and the start/end times of each MINT2 job in
# jobtimes.txt), see vfold/myGridpackTable.py for the timing analysis.

set -e
set -o pipefail

usage() {
  echo "Usage:   $0 [-mode F0|F1|F2|F|C] [-backend none|sse4|avx2|512y|512z|cuda] [-vecsize <n>] [-kbatch <n>]"
  echo "            [-seed <iseed>] [-j <ncores>] [-nevtjob <n>] <nevents>"
  echo "         (default mode: \${ENV_VFOLD_ME_MODE} if set, else C; default backend: \${ENV_VFOLD_CUDACPP_BACKEND} if set, else avx2)"
  echo "         (default seed: the MG5aMC default, i.e. the previous seed plus 1; default ncores: all cores)"
  echo "         (-nevtjob: maximum number of events per MINT2 job, nevt_job in the run_card [default -1: one job per channel])"
  echo "         (-vecsize: ENV_VFOLD_VECSIZE_USED, mode C only, e.g. the number of GPU threads per cudacpp call for cuda;"
  echo "         -kbatch: ENV_VFOLD_KPOINT_BATCH; defaults: the values set in the environment, else vfold/setupVfoldDefaults.sh)"
  echo "Example: $0 -mode C -backend avx2 -seed 1001 10000"
  echo "Example: $0 -mode C -backend cuda -vecsize 512 -kbatch 64 -seed 1001 10000"
  exit 1
}
mode=${ENV_VFOLD_ME_MODE:-C}
backend=
vecsize=
kbatch=
seed=
ncores=
nevtjob=
while [ "$1" != "" ]; do
  if [ "$1" == "-mode" ] && [ "$2" != "" ]; then mode=$2; shift 2
  elif [ "$1" == "-backend" ] && [ "$2" != "" ]; then backend=$2; shift 2
  elif [ "$1" == "-vecsize" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then vecsize=$2; shift 2
  elif [ "$1" == "-kbatch" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then kbatch=$2; shift 2
  elif [ "$1" == "-seed" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then seed=$2; shift 2
  elif [ "$1" == "-j" ] && [[ "$2" =~ ^[1-9][0-9]*$ ]]; then ncores=$2; shift 2
  elif [ "$1" == "-nevtjob" ] && [[ "$2" =~ ^(-1|[1-9][0-9]*)$ ]]; then nevtjob=$2; shift 2
  elif [ "${1:0:1}" == "-" ]; then usage
  else break; fi
done
if [ "$1" == "" ] || [ "$2" != "" ] || ! [[ "$1" =~ ^[1-9][0-9]*$ ]]; then usage; fi
nevents=$1
case ${mode} in F0|F1|F2|F|C) ;; *) echo "ERROR! Invalid mode ${mode}"; usage;; esac
if [ "${vecsize}" != "" ] && [ "${mode}" != "C" ]; then echo "ERROR! -vecsize is only used in mode C"; usage; fi

cd $(dirname $0)/..
procdir=$(pwd -P)
gpdir=vfold/gridpack
if [ ! -f ${gpdir}/gridpack.txt ] || [ ! -f ${gpdir}/grids/job_status.pkl ]; then
  echo "ERROR! ${procdir} is not a MadVfold gridpack (no ${gpdir}/gridpack.txt or ${gpdir}/grids/job_status.pkl)"
  exit 1
fi
if ls -d Events/run_[0-9]* >& /dev/null; then
  echo "WARNING! Events/run_* directories exist: the new run will be added to them"
fi

# The vfold environment: the mode and backend from the command line, the cudacpp libraries
# of this gridpack (wherever it has been unpacked), and the defaults for all other variables
export ENV_VFOLD_ME_MODE=${mode}
if [ "${backend}" != "" ]; then export ENV_VFOLD_CUDACPP_BACKEND=${backend}; fi
export ENV_VFOLD_CUDACPP_BASE=${procdir}/lib/cudacpp
# (a new backend without -vecsize gets the default vecsize of that backend, not the one in the environment)
if [ "${backend}" != "" ]; then unset ENV_VFOLD_VECSIZE_USED; fi
if [ "${vecsize}" != "" ]; then export ENV_VFOLD_VECSIZE_USED=${vecsize}; fi
if [ "${kbatch}" != "" ]; then export ENV_VFOLD_KPOINT_BATCH=${kbatch}; fi
if [ "${mode}" != "C" ]; then unset ENV_VFOLD_CUDACPP_BACKEND ENV_VFOLD_VECSIZE_USED; fi
source vfold/setupVfoldDefaults.sh > /dev/null
if [ "${mode}" == "C" ]; then
  bld=${ENV_VFOLD_CUDACPP_BASE}/build.${ENV_VFOLD_CUDACPP_BACKEND}_d_inl0_hrd0
  if [ ! -d ${bld} ]; then
    echo "ERROR! No cudacpp libraries for backend ${ENV_VFOLD_CUDACPP_BACKEND} in this gridpack (no ${bld})"
    echo "Available backends: $(cd ${ENV_VFOLD_CUDACPP_BASE} 2>/dev/null && ls -d build.* | sed 's/^build\.//; s/_d_inl0_hrd0$//' | tr '\n' ' ')"
    exit 1
  fi
fi
# The external libraries (Ninja, COLLIER) copied into the gridpack by genGridpack.sh
export LD_LIBRARY_PATH=${procdir}/lib/ext:${LD_LIBRARY_PATH}
# Read the cudacpp libraries once before the timed jobs: on a node with little free memory
# they may have been dropped from the page cache since the last run, and reading them again
# from disk at the first dlopen in each P directory adds up to ~1 s to Bridge_create_delete
if [ "${mode}" == "C" ]; then find ${bld} -name '*.so' -exec cat {} + > /dev/null; fi

# The run_card: number of events, seed and events per job (MINT0/MINT1 parameters are irrelevant with -o)
# The configuration: number of cores (multicore mode)
for f in Cards/run_card.dat Cards/amcatnlo_configuration.txt; do command cp -p ${f} ${f}.gridpack; done
sed -i "s/.*= nevents /  ${nevents} = nevents /" Cards/run_card.dat
if [ "${seed}" != "" ]; then sed -i "s/.*= iseed /  ${seed} = iseed /" Cards/run_card.dat; fi
if [ "${nevtjob}" != "" ]; then sed -i "s/.*= nevt_job /  ${nevtjob} = nevt_job /" Cards/run_card.dat; fi
sed -i "s/^#* *run_mode *=.*/run_mode = 2/" Cards/amcatnlo_configuration.txt
if [ "${ncores}" != "" ]; then
  sed -i "s/^#* *nb_core *=.*/nb_core = ${ncores}/" Cards/amcatnlo_configuration.txt
else
  sed -i "s/^#* *nb_core *=.*/# nb_core = None/" Cards/amcatnlo_configuration.txt
fi
restoreCards() {
  for f in Cards/run_card.dat Cards/amcatnlo_configuration.txt; do
    if [ -f ${f}.gridpack ]; then command mv -f ${f}.gridpack ${f}; fi
  done
}
trap restoreCards EXIT

# Restore the MINT0/MINT1 grids (MINT2 rewrites some of the files in the channel directories)
rm -rf SubProcesses/P*/GF*
command cp -p ${gpdir}/grids/job_status.pkl SubProcesses/
for pgf in $(cd ${gpdir}/grids; ls -d P*/GF*); do
  mkdir -p SubProcesses/${pgf}
  command cp -p ${gpdir}/grids/${pgf}/* SubProcesses/${pgf}/
done

# The log (in the format of vfold/myLaunch.sh, which vfold/myTimingTable.py can also read)
log=$(pwd)/GRIDPACKLOG.txt
dumpENV() {
  env | grep -E '^(ENV_VFOLD_|ENV_VFOLDTEST_|CUDACPP_RUNTIME_|LD_PRELOAD=|MALLOC_CONF=)' | sort # step 19d: also jemalloc (pyAmpliCol)
  echo "GRIDPACK_NEVENTS=${nevents}"
  echo "GRIDPACK_SEED=${seed}"
  echo "GRIDPACK_NCORES=${ncores:-$(nproc)}"
  echo "GRIDPACK_NEVTJOB=${nevtjob}"
}
{
  echo "HOSTNAME: $(hostname)"
  echo "GRIDPACK: ${procdir}"
  echo "EXECUTING: $0 $*"
  cat ${gpdir}/gridpack.txt | sed 's/^/CREATION: /'
  dumpENV
} > ${log}

# Generate the events (MINT2 only, no compilation, no shower, no questions)
before=$(ls -d Events/run_[0-9]* 2>/dev/null || true)
status=0
startns=$(date +%s%N)
echo "START_NS=${startns}" >> ${log}
if ! ./bin/generate_events -f -p -o -x 2>&1 | tee -a ${log}; then status=1; fi
endns=$(date +%s%N)
echo "END_NS=${endns}" >> ${log}
echo "ELAPSED: $(echo ${startns} ${endns} | awk '{printf("%.3f", ($2-$1)/1e9)}') seconds" | tee -a ${log}
if ls run_*_debug.log >& /dev/null; then echo "ERROR! run_*_debug.log file has been created" | tee -a ${log}; status=1; fi
echo "STATUS=${status}" | tee -a ${log}

# Collect the logs and the start and end times of each MINT2 job: the ajob script removes
# and recreates log.txt in the channel directory when it starts the job, and appends the
# job's wall time to it at the end, so its birth and modification times are the start and
# end times of the job (in ns since the epoch)
runDir=$(ls -1trd Events/run_[0-9]* 2>/dev/null | tail -1)
if [ "${runDir}" == "" ] || echo "${before}" | grep -qx "${runDir}"; then
  runDir=Events/run_gridpack_$(date +%Y%m%d-%H%M%S); mkdir -p ${runDir}
  echo "WARNING! no new run directory was created by MG5aMC: logs copied to ${runDir}"
fi
jt=${runDir}/jobtimes.txt
echo "# channel start_ns end_ns (MINT2 jobs; generate_events from ${startns} to ${endns})" > ${jt}
for d in SubProcesses/P*/GF*; do
  pgf=${d#SubProcesses/}
  if [ ! -f ${d}/log_MINT2.txt ]; then continue; fi
  mkdir -p ${runDir}/${pgf}
  for f in log_MINT2.txt res_2.dat; do if [ -f ${d}/${f} ]; then command cp -p ${d}/${f} ${runDir}/${pgf}/; fi; done
  if [ -f ${d}/log.txt ]; then
    b=$(stat -c %w ${d}/log.txt); m=$(stat -c %y ${d}/log.txt)
    if [ "${b}" != "-" ]; then
      echo "${pgf} $(date +%s%N -d "${b}") $(date +%s%N -d "${m}")" >> ${jt}
    else
      echo "${pgf} -1 $(date +%s%N -d "${m}")" >> ${jt} # (no birth time on this filesystem)
    fi
  fi
done
command mv -f ${log} ${runDir}/GRIDPACKLOG.txt
# A copy named LOG.txt, for vfold/myTimingTable.py (which reads the ENV_* lines in it)
command cp -p ${runDir}/GRIDPACKLOG.txt ${runDir}/LOG.txt
rm -f ${runDir}/RunMaterial.tar.gz
echo "Output in ${runDir}"
exit ${status}
