#!/bin/bash
cd /tmp/mws
while true; do
  python3 src/merge_peaks.py > out/refresh.log 2>&1 && python3 src/select_objects.py >> out/refresh.log 2>&1
  if [ $(ls out/peaks/*.json | wc -l) -ge 469 ]; then touch out/final_select.flag; break; fi
  sleep 600
done
