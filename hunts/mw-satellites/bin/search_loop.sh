#!/bin/bash
# repeatedly run search on patches whose sweeps are ready; worker id $1 of $2
cd /tmp/mws
while true; do
  left=0
  for p in $(cat pix8_order_south.txt); do
    [ $((p % $2)) -ne $1 ] && continue
    [ -f out/peaks/p8_$p.json ] && continue
    left=1
    python3 src/search.py $p >> out/search_w$1.log 2>&1
  done
  [ $left -eq 0 ] && break
  sleep 120
done
echo DONE >> out/search_w$1.log
