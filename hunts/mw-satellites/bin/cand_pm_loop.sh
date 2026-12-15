#!/bin/bash
cd /tmp/mws
MWS_SHARD=$1/$2 MWS_DONE=out/cands_pm_prev.csv,out/cands_pm.csv python3 src/pmstage.py out/cands_imaging_p2.csv out/cands_pm_$1.csv 5.5 >> out/cands_pm_$1.log 2>&1
