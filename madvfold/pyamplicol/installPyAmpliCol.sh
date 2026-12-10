#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Step 19b: install pyAmpliCol for mode VP of the virtuals into this directory
# (none of this is committed, see .gitignore):
# 1. venv/: a Python 3.12 venv with pyamplicol from PyPI (used unchanged)
# 2. the restriction vfold_wt0 (models/restrict_vfold_wt0.dat) in its loop_sm model
# 3. lib/libvfold_pyamplicol.so (make -C src: the interface, linked with the
#    static C API of pyAmpliCol's virtual runtime, unpacked from the wheel into sdk/)
# 4. pyamplicol self-test (with jemalloc preloaded, see README.md for SELinux)
# Then: bin/genArtifacts.sh for each process directory (artifacts/).
#
# Usage: installPyAmpliCol.sh [python3.12]   (default: the LCG Python 3.12 of cvmfs)
# (run it, do not source it: it refuses to be sourced)

# Refuse to be sourced (its 'set -e' and 'exit' would close the calling shell)
if [ "${BASH_SOURCE[0]}" != "$0" ]; then
  echo "ERROR! Do not source ${BASH_SOURCE[0]}, run it: ${BASH_SOURCE[0]} [python3.12]" >&2
  return 1
fi

set -e
set -o pipefail
Y=$(cd $(dirname $0); pwd -P)
PY=${1:-/cvmfs/sft.cern.ch/lcg/releases/Python/3.12.11-531c6/x86_64-el9-gcc11-opt/bin/python3}
VERSION=1.0.4
JEMALLOC=/cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2
$PY -c 'import sys; sys.exit(0 if sys.version_info[:2] == (3, 12) else 1)' || { echo "ERROR! $PY is not Python 3.12"; exit 1; }
if [ ! -d $Y/venv ]; then echo "== create $Y/venv"; $PY -m venv $Y/venv; fi
echo "== pip install pyamplicol==$VERSION"
$Y/venv/bin/pip install --disable-pip-version-check -q pyamplicol==$VERSION
M=$($Y/venv/bin/python -c 'import os, pyamplicol; print(os.path.join(os.path.dirname(pyamplicol.__file__), "assets", "models", "ufo", "loop_sm"))')
[ -d $M ] || { echo "ERROR! $M not found"; exit 1; }
cp $Y/models/restrict_vfold_wt0.dat $M/
echo "== installed $M/restrict_vfold_wt0.dat"
make -C $Y/src
echo "== pyamplicol self-test"
LD_PRELOAD=$JEMALLOC MALLOC_CONF=dss:disabled $Y/venv/bin/pyamplicol self-test < /dev/null
echo "== done: ENV_VFOLD_PYAC_BASE=$Y"
