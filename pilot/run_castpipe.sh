#!/bin/sh
# Run the gene-tree-only CAST pipeline (castpipe7q) on one file of gene trees.
#
#   pilot/run_castpipe.sh <genes.tre> <output prefix> [--two-study] [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
#
# <genes.tre> holds one Newick gene tree per line. Outputs, all named <output prefix>.<suffix>:
#   tree           final species tree (also written as pipe.tre)
#   pipe.json      detector values and the branch taken
#   partial.json   screened partial outputs (backbone with placement sets, two-study subset tree) when a detector fires
#   cast.tre       the new-CAST tree the pipeline started from (written when --cast-tree is not given)
# Options are passed to castpipe7q.py unchanged (see its header). Needs the tools listed in pilot/DEPENDENCIES.md.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
PYTHON=${PYTHON:-python3}

if [ "$#" -lt 2 ]; then
    sed -n '2,11p' "$0" | sed 's/^# \{0,1\}//'
    exit 2
fi

missing=0
need() { command -v "$1" >/dev/null 2>&1 || { echo "missing: $1 ($2)" >&2; missing=1; }; }
need "$PYTHON" "Python 3.11 or newer"
need Rscript "R"
Rscript -e 'quit(status = !requireNamespace("ape", quietly = TRUE))' >/dev/null 2>&1 || { echo "missing: R package ape" >&2; missing=1; }
"$PYTHON" -c 'import numpy, dendropy' 2>/dev/null || { echo "missing: Python packages numpy and dendropy" >&2; missing=1; }
for b in asteroid_lowmem_pg prec.asteroid_score_arm64 prec.asteroid_score_pg_arm64; do
    [ -x "$HERE/bin/$b" ] || { echo "missing: $HERE/bin/$b (Asteroid build, see DEPENDENCIES.md)" >&2; missing=1; }
done
[ "$missing" -eq 0 ] || exit 1

# One thread per process, as in the experiments.
for v in OMP_NUM_THREADS OPENBLAS_NUM_THREADS VECLIB_MAXIMUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS ASTEROID_THREADS; do
    eval "[ -n \"\${$v:-}\" ] || export $v=1"
done
exec "$PYTHON" "$HERE/castpipe7q.py" "$@"
