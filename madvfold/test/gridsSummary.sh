#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by: A. Valassi (Nov 2026) for the MadVfold project.
#
# Step 16v: print the summary.txt of a grids directory (e.g. madvfold/test/grids/pp_ttx/folding_8_4_1,
# or vfold/gridpack/grids of a gridpack) from the res_1.dat of its channels <Pdir>/GF<channel>.
# One line per channel and one for the sum (pb): the ABS integral and the integral with their
# errors (from res_1.dat; the errors of the sum are added in quadrature), and the fraction of
# negative weights f- = (1 - integral/ABS integral)/2 (without an error: the integral and the
# ABS integral are computed from the same points, and their correlation is not in res_1.dat),
# and its cost C(f-) = 1/(1-2f-)^2 = (ABS integral/integral)^2, i.e. the number of events needed
# for the statistical precision of one event with only positive weights.
# Used by genGridpack.sh; it may also be used to recompute an existing summary.txt.

if [ "$1" == "" ] || [ "$2" != "" ] || [ ! -d "$1" ]; then echo "Usage: $0 <griddir>"; exit 1; fi
griddir=$1
pgfs=$(cd ${griddir}; ls -d P*/GF* 2>/dev/null | sort -V)
if [ "${pgfs}" == "" ]; then echo "ERROR! No channels <Pdir>/GF* in ${griddir}" > /dev/stderr; exit 1; fi
for pgf in ${pgfs}; do
  if [ ! -f ${griddir}/${pgf}/res_1.dat ]; then echo "ERROR! Missing ${griddir}/${pgf}/res_1.dat" > /dev/stderr; exit 1; fi
done
# The negative weight fraction in percent (- if the ABS integral is 0) and its cost (- if the integral is 0)
fneg='function fneg(a,i){ if (a==0) return "     -"; return sprintf("%5.2f%%",50*(1-i/a)) }
      function cneg(a,i){ if (i==0) return "    -"; return sprintf("%5.2f",(a/i)^2) }'
for pgf in ${pgfs}; do
  awk -v c=${pgf} "${fneg}"' {printf("%-20s ABS %.4e +- %.4e | Integral %.4e +- %.4e | f- %s | C(f-) %s\n",c,$1,$2,$3,$4,fneg($1,$3),cneg($1,$3))}' ${griddir}/${pgf}/res_1.dat
done
for pgf in ${pgfs}; do cat ${griddir}/${pgf}/res_1.dat; done | \
  awk "${fneg}"' {a+=$1; ea+=$2*$2; i+=$3; ei+=$4*$4} END{printf("%-20s ABS %.4e +- %.4e | Integral %.4e +- %.4e | f- %s | C(f-) %s\n","SUM",a,sqrt(ea),i,sqrt(ei),fneg(a,i),cneg(a,i))}'
