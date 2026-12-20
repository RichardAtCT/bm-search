#!/bin/bash
# keep building per-sweep maps until all sweeps are done and downloads finished
while true; do
  NPROC=3 python3 /tmp/streams/src/build_maps.py >> /tmp/streams/logs/build.log 2>&1
  n=$(ls /tmp/streams/data/maps/per_sweep/*.npz 2>/dev/null | wc -l)
  if ! pgrep -f "xargs -P" >/dev/null && [ $n -ge $(ls /tmp/streams/data/sweeps/*.parquet | wc -l) ]; then echo DONE >> /tmp/streams/logs/build.log; break; fi
  sleep 60
done
