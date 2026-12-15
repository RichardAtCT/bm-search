#!/bin/bash
# usage: dl.sh "QUERY" [maxrec] ; retries on 'too many clients'
for i in $(seq 1 30); do
  out=$(curl -s --max-time 600 "https://datalab.noirlab.edu/tap/sync" --data-urlencode "QUERY=$1" --data-urlencode "LANG=ADQL" --data-urlencode "REQUEST=doQuery" --data-urlencode "MAXREC=${2:-1000000}" --data-urlencode "FORMAT=csv")
  if echo "$out" | head -c 400 | grep -q "too many clients\|JDBC"; then sleep $((5+RANDOM%15)); continue; fi
  echo "$out"; exit 0
done
echo "FAILED" >&2; exit 1
