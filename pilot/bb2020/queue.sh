#!/bin/bash
# AE on reps 01-10 x 5 levels, then MF on reps 01-03 x 5 levels, for one G.
G=$1
export PATH=$HOME/miniconda3/envs/cs581pilot/bin:$PATH
PY=$HOME/miniconda3/envs/cs581pilot/bin/python
$PY /tmp/proj_pilot/bb2020/repro.py $G 1-10 400,1024,2500,5625,10100 ae
$PY /tmp/proj_pilot/bb2020/repro.py $G 1-3 400,1024,2500,5625,10100 mf
echo QUEUE_DONE
