#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Make a VP (pyAmpliCol) gridpack from an existing MadLoop gridpack (e.g. the 18v ppttjj
# gridpacks of Tables 21-24, generated before step 19b): unpack it directly under
# madvfold/DEV (the makefiles use relative paths to HEPTools), apply
# patches/step19b_subprocesses.diff (the SubProcesses files of the overlay of
# step 19b), add VP/VPb1/VPb to the CT_interface.f of every V directory (as the
# overlay's CT_interface.inc of step 19b), add the dispatcher symlinks,
# rebuild madevent_mintMC in every P directory, repack (top directory name unchanged).
#
# Usage: mkPyacGridpack.sh <gridpack.tar.gz> <out.tar.gz> [parallel makes, default 3]
# Example: mkPyacGridpack.sh ../DEV/ppttjj_GRIDPACKS/ppttjj_18v_gridpack_f111.tar.gz gridpacks/ppttjj_18v_pyac_gridpack_f111.tar.gz
# The unpacked directory is kept as madvfold/DEV/<top directory>_pyac.

set -o pipefail
gp=$(readlink -f "$1" 2>/dev/null); out=$(readlink -f "$2" 2>/dev/null); np=${3:-3}
[ -f "$gp" ] && [ "$2" != "" ] || { sed -n '2,/^set -o/p' $0 | grep '^#'; exit 1; }
[ -e "$out" ] && { echo "ERROR! $out exists"; exit 1; }
Y=$(cd $(dirname $0)/.. && pwd -P); DEV=$(cd $Y/../DEV && pwd -P)
export TMPDIR=${TMPDIR:-/dev/shm/claude_tmp}
top=$(tar tzf $gp | head -1); top=${top%%/*}
N=$DEV/${top}_pyac
[ -e $DEV/$top ] && { echo "ERROR! $DEV/$top exists"; exit 1; }
[ -e $N ] && { echo "ERROR! $N exists"; exit 1; }
echo "== $(date) unpack $gp into $N"
cd $DEV && tar xzf $gp && command mv $DEV/$top $N || exit 1
cd $N && patch -p1 < $Y/patches/step19b_subprocesses.diff | tail -3 || exit 1
cd $N/SubProcesses; n=0
for P in P*/; do P=${P%/}; V=$(command ls -d $P/V0_* | head -1)
  /usr/bin/python3.9 - $V/CT_interface.f <<'E' || exit 1
import sys
f=sys.argv[1]; s=open(f).read()
if "'VPb1'" in s: sys.exit(0) # already there
old="""          ELSEIF (VAL(1:LENVAL).NE.'VS') THEN
"""
new="""C           Step 19b: VP, VPb1, VPb (the virtuals from pyAmpliCol, see
C           BinothLHA.f: MadLoop is not called) are VS here
          ELSEIF (VAL(1:LENVAL).EQ.'VP'.OR.VAL(1:LENVAL).EQ.'VPb1'
     $       .OR.VAL(1:LENVAL).EQ.'VPb') THEN
            MODE=0
          ELSEIF (VAL(1:LENVAL).NE.'VS') THEN
"""
assert s.count(old)==1, f
open(f,'w').write(s.replace(old,new))
E
  [ -L $P/vfold_vninja_dispatcher.cpp ] && [ ! -e $P/vfold_pyac_dispatcher.cpp ] && ln -s ../vfold_pyac_dispatcher.cpp $P/vfold_pyac_dispatcher.cpp
  n=$((n+1))
done
echo "== $(date) patched $n P directories; make madevent_mintMC ($np in parallel)"
ls -d P*/ | sed 's|/||' | xargs -P $np -I{} sh -c 'cd {} && make madloop=true madevent_mintMC > make_pyac.log 2>&1; echo "{} $?"' | sort > $N/make_pyac_all.log
cat $N/make_pyac_all.log
bad=$(awk '$2!=0' $N/make_pyac_all.log | wc -l)
[ $bad == 0 ] || { echo "ERROR! $bad P directories failed (see P*/make_pyac.log)"; exit 1; }
nok=$(for P in P*/; do strings $P/madevent_mintMC | grep -c ENV_VFOLD_PYAC_BASE; done | grep -c -v '^0$')
echo "== $nok P directories have the VP code in madevent_mintMC"
echo "== $(date) pack $out"
cd $DEV && tar czf $out --transform "s|^${top}_pyac|$top|" ${top}_pyac || exit 1
ls -la $out; echo "== $(date) DONE"
