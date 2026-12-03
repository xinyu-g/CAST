#!/bin/bash
# Fixed-position fill tests. Run from /tmp via the symlink.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=~/miniconda3/envs/cs581pilot/bin:$PATH
M=pos50_max,pos75_max,pos50_bl,pos75_bl,pos100_bl
cd /tmp
python /tmp/proj_pilot/skims/columbicola_position.py /tmp/proj_pilot/data/skims/columbicola/skmer-dist-jc.txt /tmp/proj_col/tree/Boyd.SystBiol.CorrectedData.15.Sep.16.nex /tmp/proj_pilot/skims/columbicola_map.tsv /tmp/proj_pilot/data/skims/columbicola/runs_position 10
for ds in njm simphy astral2; do TF_TAG=_pos python /tmp/proj_pilot/tree_free.py $ds $M 4; done
for ds in njm simphy astral2; do AB_TAG=_pos python /tmp/proj_pilot/twostage_ablation.py $ds $M 4; done
echo QUEUE_DONE
