#!/bin/bash
# Rerun of the NJMerge (est) and ASTRAL-II research results on the fixed matrix.
# Results get the tag _fix; the earlier files are not touched. Run from /tmp via the symlink.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=~/miniconda3/envs/cs581pilot/bin:$PATH FULL_DIR=full_fix
cd /tmp
python /tmp/proj_pilot/build_fix_mirror.py 4
B=bnd_bl,bnd_cal,bnd_bl_it,bnd_bl_soft,bnd_bl_bionj
P=pos50_max,pos75_max,pos50_bl,pos75_bl,pos100_bl
TF_TAG=_fix python /tmp/proj_pilot/tree_free.py njm tri_fme,xia,hyb,ae_fme,mf_fme,$B,$P 4
TF_TAG=_fix python /tmp/proj_pilot/tree_free.py astral2 tri_fme,xia,hyb,$B,$P 4
for ds in njm astral2; do
  AB_TAG=_fix python /tmp/proj_pilot/twostage_ablation.py $ds calfill,calpy,tri,xia,hyb,bionjs,bl,upgma,random,$B,$P 4
done
FD_TAG=_fix FD_SCRATCH=/tmp/proj_pilot/logs/fill_diag_tmp python /tmp/proj_pilot/fill_diagnostic.py njm,astral2
echo QUEUE_DONE
