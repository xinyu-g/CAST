#!/bin/bash
# M1 (bound-constrained refill) queue (2026-11-08). Run from /tmp via the symlink.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=~/miniconda3/envs/cs581pilot/bin:$PATH
M=bnd_bl,bnd_cal,bnd_bl_it,bnd_bl_soft,bnd_bl_bionj
cd /tmp
for ds in njm simphy astral2; do
  TF_TAG=_m1 python /tmp/proj_pilot/tree_free.py $ds $M 4
done
for ds in njm simphy astral2; do
  AB_TAG=_m1 python /tmp/proj_pilot/twostage_ablation.py $ds $M 4
done
echo QUEUE_DONE
