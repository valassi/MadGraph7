#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).

# The name <proc> of a process directory for its MINT0/MINT1 grids in
# madvfold/test/grids/<proc> (see madvfold/test/grids/README), used by
# madvfold/test/makeGrids.sh, madvfold/test/setupVfoldTests.sh and
# madvfold/DEV/genGridpack.sh:
# - with a single SubProcesses/P<n>_<name> directory, <proc> is <name>, the name
#   used by MadGraph, whatever the name of the process directory and the order of
#   the particles in the generate command (e.g. epem_bbbxbx for
#   'generate e+ e- > b b~ b b~ [QCD]', also in madvfold/DEV/eebbbb_vfgen)
# - with several P directories, <proc> is built from the generate command in
#   Cards/proc_card_mg5.dat, as the default names of madvfold/DEV/genProc.sh
#   (e.g. pp_ttx for 'generate p p > t t~ [QCD]', pp_ttxj for 'generate p p >
#   t t~ j [QCD]'); a single generate command (no 'add process') is required
# As the same generate command may give different P directories (e.g. with
# another model or another number of flavours), the P directories of the grids
# are listed in madvfold/test/grids/<proc>/pdirs.txt, and must be those of the
# process directory that uses them (-check).
#
# Usage: gridsProcName.sh <procdir>                  (print <proc>)
#        gridsProcName.sh -pdirs <procdir>           (print the P directories, as in pdirs.txt)
#        gridsProcName.sh -check <procdir> <gridsdir> (fail unless <gridsdir>/pdirs.txt lists the P directories)

set -e
set -o pipefail

usage() {
  echo "Usage:   $0 [-pdirs] <procdir>" >&2
  echo "         $0 -check <procdir> <gridsdir>" >&2
  exit 1
}
what=name
if [ "$1" == "-pdirs" ] || [ "$1" == "-check" ]; then what=${1#-}; shift; fi
if [ "$1" == "" ]; then usage; fi
if [ "${what}" == "check" ] && { [ "$2" == "" ] || [ "$3" != "" ]; }; then usage; fi
if [ "${what}" != "check" ] && [ "$2" != "" ]; then usage; fi
procdir=$1
if [ ! -d ${procdir}/SubProcesses ]; then echo "ERROR! No ${procdir}/SubProcesses directory" >&2; exit 1; fi

pdirs=$(cd ${procdir}/SubProcesses; for d in P*_*; do if [ -d ${d} ]; then echo ${d}; fi; done)
if [ "${pdirs}" == "" ]; then echo "ERROR! No SubProcesses/P* directory in ${procdir}" >&2; exit 1; fi

if [ "${what}" == "pdirs" ]; then
  echo "${pdirs}"
elif [ "${what}" == "check" ]; then
  gridsdir=$2
  if [ ! -f ${gridsdir}/pdirs.txt ]; then echo "ERROR! No ${gridsdir}/pdirs.txt" >&2; exit 1; fi
  if [ "$(cat ${gridsdir}/pdirs.txt)" != "${pdirs}" ]; then
    echo "ERROR! The P directories of the grids in ${gridsdir} (pdirs.txt) differ from those of ${procdir}" >&2
    echo "ERROR! Grids:   $(cat ${gridsdir}/pdirs.txt | tr '\n' ' ')" >&2
    echo "ERROR! Process: $(echo ${pdirs})" >&2
    exit 1
  fi
elif [ "$(echo "${pdirs}" | wc -l)" == "1" ]; then
  echo ${pdirs#P*_}
else
  card=${procdir}/Cards/proc_card_mg5.dat
  gencmds=$(grep -E '^ *(generate|add +process) ' ${card} || true)
  if [ "$(echo "${gencmds}" | grep -c .)" != "1" ] || ! echo "${gencmds}" | grep -qE '^ *generate '; then
    echo "ERROR! ${card} must have a single generate command (and no 'add process') for a process with several P directories" >&2
    exit 1
  fi
  # As in madvfold/DEV/genProc.sh: drop '[...]', '@N' and coupling orders
  echo "${gencmds}" | sed -e 's/^ *generate *//' -e 's/\[.*$//' -e 's/@.*$//' | awk '{for(i=1;i<=NF;i++) if($i!~/[=^]/) printf("%s",$i); print ""}' | sed -e 's/>/_/' -e 's/+/p/g' -e 's/-/m/g' -e 's/~/x/g'
fi
