#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
# Run a command, killing it if its resident memory (with children) exceeds $MAXRSS_KB (aicoral92 has 6 GB and serves /data)
MAXRSS_KB=${MAXRSS_KB:-2500000}
"$@" &
pid=$!
peak=0
while kill -0 $pid 2>/dev/null; do
  rss=$(ps -o rss= --ppid $pid --pid $pid 2>/dev/null | awk '{s+=$1} END{print s+0}')
  [ "$rss" -gt "$peak" ] && peak=$rss
  if [ "$rss" -gt "$MAXRSS_KB" ]; then echo "WATCHDOG: RSS ${rss} kB > ${MAXRSS_KB} kB, killing"; pkill -KILL -P $pid; kill -KILL $pid; fi
  sleep 1
done
wait $pid; rc=$?
echo "WATCHDOG: exit $rc, peak RSS ${peak} kB"
exit $rc
