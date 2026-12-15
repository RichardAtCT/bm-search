#!/bin/bash
s=$1; base=${s%.fits}; out=/tmp/mws/data/sweeps/$base.parquet
[ -f $out ] && exit 0
U=https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr11/south/sweep/11.0/$s
f=/tmp/mws/data/dl/$s
for i in 1 2 3 4 5; do
  curl -s --fail --max-time 1800 -C - -o $f $U && break; sleep $((10*i))
done
python3 /tmp/mws/src/reduce_sweep.py $f $out || echo "REDUCE FAIL $s"
rm -f $f
