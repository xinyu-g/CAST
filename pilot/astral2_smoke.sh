#!/bin/bash
# Waits for the step-2 queue, reruns the NJMerge tree-free pass (u2 crash fixed), then smoke-tests astral2.py.
until grep -q TF_QUEUE_DONE /tmp/proj_pilot/logs/tree_free_bb.log; do
  pgrep -f "tree_free_queue.sh" >/dev/null || break
  sleep 60
done
export PATH=$HOME/miniconda3/envs/cs581pilot/bin:$PATH
PY=$HOME/miniconda3/envs/cs581pilot/bin/python
cd /tmp
$PY /tmp/proj_pilot/tree_free.py njm tri_fme,xia,ae_fme,mf_fme 3 > /tmp/proj_pilot/logs/tree_free_njm_rerun.log 2>&1
echo NJM_RERUN_DONE
date
$PY /tmp/proj_pilot/astral2.py 1-2 est high,low
date
echo A2_SMOKE_DONE
