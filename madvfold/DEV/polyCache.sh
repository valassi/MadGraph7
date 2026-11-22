#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).

# Cache of the compilation of the MadLoop polynomial.f of a process directory, for genGridpack.sh -fcache
# (step 17c): this is by far the slowest Fortran file (in ppttjj, 35 to 60 minutes for each rank-4 V0
# directory and more than two hours for the rank-5 V0_gg_ttxgg), and it does not depend on the folding,
# the mode or the run cards, so that its compilation can be reused across gridpacks (e.g. several foldings).
# This is the same cache as that of vfold/myLaunch.sh (step 14m), with the same keys, so that the two can
# share a cache directory (e.g. madvfold/DEV/fcache): only polynomial.f is cached, as it uses no vfold code
# and its module POLYNOMIAL_CONSTANTS is only used in its V0 directory; the key includes all it depends on
# (the key is computed before the build, which changes Source/make_opts), so that an entry is never stale;
# polynomial.o and polynomial_constants.mod are stored together, in <cachedir>/polynomial_<key>.
#
# - 'restore' computes the keys of all V0 directories (in vfold/polycache_keys.txt) and copies the
#   cached polynomial.o and polynomial_constants.mod into them, newer than polynomial.f (so that make
#   does not rebuild them); it must be called before the build, in the same environment (FC, FFLAGS).
# - 'store' copies into the cache, atomically, the polynomial.o and polynomial_constants.mod that have
#   been compiled by the build (newer than vfold/polycache_keys.txt), if they are not cached yet.

set -e
set -o pipefail

usage() {
  echo "Usage:   $0 restore|store <cachedir> <procdir>"
  echo "         (restore before the build, store after the build, in the same environment)"
  exit 1
}
if [ "$3" == "" ] || [ "$4" != "" ]; then usage; fi
action=$1
if [ "${action}" != "restore" ] && [ "${action}" != "store" ]; then usage; fi
if [ ! -d "$2" ]; then echo "ERROR! Cache directory $2 not found"; exit 1; fi
cachedir=$(cd $2; pwd -P)
if [ ! -d "$3/SubProcesses" ] || [ ! -f "$3/Source/make_opts" ]; then echo "ERROR! $3 is not a process directory"; exit 1; fi
cd $3
keys=vfold/polycache_keys.txt

if [ "${action}" == "restore" ]; then
  mkdir -p vfold
  rm -f ${keys}
  nv=0; nr=0
  for v in SubProcesses/P*/V0_*; do
    if [ ! -f ${v}/polynomial.f ]; then continue; fi
    # (the same key as in vfold/myLaunch.sh)
    key=$( (cat ${v}/polynomial.f ${v}/coef_specs.inc ${v}/loop_max_coefs.inc ${v}/makefile Source/make_opts; echo "FC=${FC} FFLAGS=${FFLAGS}"; ${FC:-gfortran} --version | head -1) | md5sum | cut -d' ' -f1)
    echo "${v} ${key}" >> ${keys}
    nv=$((nv+1))
    entry=${cachedir}/polynomial_${key}
    if [ -f ${entry}/polynomial.o ] && [ -f ${entry}/polynomial_constants.mod ]; then
      if [ ! -f ${v}/polynomial.o ] || [ ${v}/polynomial.f -nt ${v}/polynomial.o ]; then
        command cp ${entry}/polynomial.o ${entry}/polynomial_constants.mod ${v}/
        touch ${v}/polynomial.o ${v}/polynomial_constants.mod
        echo "FCACHE: polynomial.o restored for ${v} (key ${key})"
        nr=$((nr+1))
      fi
    fi
  done
  echo "FCACHE: ${nr} of ${nv} polynomial.o restored from ${cachedir}"
  # (the time stamp for 'store': only what is compiled after this is stored)
  sleep 1
  touch ${keys}
else
  if [ ! -f ${keys} ]; then echo "ERROR! ${keys} not found (call 'restore' before the build)"; exit 1; fi
  ns=0
  while read v key; do
    entry=${cachedir}/polynomial_${key}
    # Only what has been compiled by this build, written atomically
    if [ ! -d ${entry} ] && [ -f ${v}/polynomial.o ] && [ ${v}/polynomial.o -nt ${keys} ] && [ -f ${v}/polynomial_constants.mod ]; then
      tmp=$(mktemp -d ${cachedir}/tmp.XXXXXX)
      command cp ${v}/polynomial.o ${v}/polynomial_constants.mod ${tmp}/
      if command mv -T ${tmp} ${entry} 2>/dev/null; then
        echo "FCACHE: polynomial.o stored for ${v} (key ${key})"
        ns=$((ns+1))
      else
        command rm -rf ${tmp}
      fi
    fi
  done < ${keys}
  echo "FCACHE: ${ns} polynomial.o stored in ${cachedir}"
fi
