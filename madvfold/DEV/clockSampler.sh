#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).

# Log the CPU clock and the load of this node while a test runs, to tell node
# effects (turbo, thermal or power limits, other load) from code effects.
#
# "clockSampler.sh <logfile> [<seconds>]" runs until it is killed: it writes a
# header (host, CPU model, cpufreq governor/driver, turbo setting) and then
# every <seconds> (default 5) one line with the time, the "cpu MHz" values of
# /proc/cpuinfo over all CPUs (mean, median, p90, max: on recent kernels these
# are effective clocks from APERF/MPERF; idle CPUs pull the mean and median
# down, the p90 and max follow the busy ones) and the 1-minute load average.
# "clockSampler.sh -summary <logfile>" prints one CLOCK line with the averages
# over all samples (and the lowest p90, to see dips).
#
# Typical use (no root needed):
#   clockSampler.sh clock.log & cpid=$!
#   ... run the test ...
#   kill ${cpid}; wait ${cpid} 2>/dev/null; clockSampler.sh -summary clock.log

if [ "$1" == "-summary" ] && [ "$2" != "" ]; then
  [ -f "$2" ] || { echo "CLOCK: no samples ($2 not found)"; exit 0; }
  awk '/^#/{if($2=="governor"){g=$3}; if($2=="no_turbo"){t=$3}; next}
       NF==7{n++; mean+=$3; med+=$4; p90+=$5; if($6>mx)mx=$6; if(n==1||$5<p90min)p90min=$5; ld+=$7; if($7>ldmx)ldmx=$7}
       END{if(n==0){print "CLOCK: no samples"; exit}
           printf "CLOCK: %d samples: MHz mean %.0f median %.0f p90 %.0f (lowest p90 %.0f) max %.0f; load mean %.1f max %.1f; governor %s no_turbo %s\n",
             n, mean/n, med/n, p90/n, p90min, mx, ld/n, ldmx, g, t}' "$2"
  exit 0
fi
if [ "$1" == "" ] || [ "${1:0:1}" == "-" ]; then
  echo "Usage: $0 <logfile> [<seconds>]   (runs until killed)"
  echo "       $0 -summary <logfile>"
  exit 1
fi
log=$1; dt=${2:-5}
sys=/sys/devices/system/cpu
rd(){ cat $1 2>/dev/null || echo n/a; }
{
  echo "# host $(hostname -s)"
  echo "# model $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
  echo "# ncpu $(nproc --all)"
  echo "# governor $(rd ${sys}/cpu0/cpufreq/scaling_governor)"
  echo "# driver $(rd ${sys}/cpu0/cpufreq/scaling_driver)"
  echo "# no_turbo $(rd ${sys}/intel_pstate/no_turbo)"
  echo "# max_freq_kHz $(rd ${sys}/cpu0/cpufreq/cpuinfo_max_freq)"
  echo "# columns: epoch time MHz_mean MHz_median MHz_p90 MHz_max load1"
} >> ${log}
trap 'exit 0' TERM INT
while true; do
  mhz=$(awk -F: '/^cpu MHz/{print $2+0}' /proc/cpuinfo | sort -n | awk '{v[NR]=$1; s+=$1}
    END{if(NR==0){print "0 0 0 0"; exit}; i50=int((NR+1)/2); i90=int(0.9*NR+0.5); if(i90<1)i90=1
        printf "%.0f %.0f %.0f %.0f", s/NR, v[i50], v[i90], v[NR]}')
  echo "$(date +%s) $(date +%H:%M:%S) ${mhz} $(cut -d' ' -f1 /proc/loadavg)" >> ${log}
  sleep ${dt} &
  wait $!
done
