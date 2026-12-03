#!/bin/bash
# Waits for the B&B repro queues, then runs AE (+ MF on NJMerge) for step 2.
until grep -q QUEUE_DONE /tmp/proj_pilot/logs/bb2020_g1.log && grep -q QUEUE_DONE /tmp/proj_pilot/logs/bb2020_g10.log; do
  pgrep -f "bb2020/queue.sh" >/dev/null || break
  sleep 60
done
export PATH=$HOME/miniconda3/envs/cs581pilot/bin:$PATH
PY=$HOME/miniconda3/envs/cs581pilot/bin/python
cd /tmp
$PY /tmp/proj_pilot/tree_free.py njm tri_fme,xia,ae_fme,mf_fme 3
$PY /tmp/proj_pilot/tree_free.py simphy tri_fme,xia,ae_fme 3
echo TF_QUEUE_DONE
