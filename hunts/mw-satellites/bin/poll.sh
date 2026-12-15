#!/bin/bash
while true; do
 r=$(curl -s --max-time 60 "https://datalab.noirlab.edu/tap/sync" --data-urlencode "QUERY=SELECT TOP 1 ra FROM delve_dr3.coadd_objects" --data-urlencode "LANG=ADQL" --data-urlencode "REQUEST=doQuery" --data-urlencode "FORMAT=csv" | head -c 200 | tr '\n' ' ')
 echo "$(date -u +%H:%M:%S) $r" >> /tmp/mws/poll.log; sleep 30; done
