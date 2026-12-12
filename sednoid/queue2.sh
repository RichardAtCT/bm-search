#!/bin/bash
cd /home/user/sed
while pgrep -f queue.sh >/dev/null; do sleep 30; done
python3 src/run_field.py chies1 150.7185 -8.3411 r 2017-02-17,2017-02-18 --workers 3 > out/chies1b.log 2>&1
python3 src/run_field.py chies2 151.9013 -7.1414 r 2017-02-15,2017-02-16 --workers 3 > out/chies2b.log 2>&1
echo DONE > out/queue2_done.txt
