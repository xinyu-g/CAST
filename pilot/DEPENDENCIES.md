# Dependencies of the gene-tree pipeline (`run_castpipe.sh`, `castpipe7q.py`)

Checked by running `castpipe7q.py` from a clone that holds only the files in this repository plus the binaries below.

| Need | Version used | Used for |
|---|---|---|
| Python | 3.11 | all scripts |
| `numpy` | 2.4 | all scripts |
| `dendropy` | 5.1 | Newick parsing |
| R | 4.4 | FastME fills (`fastme_fill2.R`, run through `Rscript`) |
| R package `ape` | 5.8 | `fastme.bal` |
| C compiler (`cc`, or `$CC`) | any | `fast_weights.py` compiles a small kernel into `pilot/_build_fast_weights/`; without a compiler it falls back to an exact but slower Python loop |
| Asteroid binaries in `pilot/bin/` | see below | tree searches and scoring inside new CAST |

`pilot/bin/` is ignored by git. The default backend (`lowmem`) needs these files there:

- `asteroid_lowmem_pg`: Asteroid v1.0 with the starting-tree and extra-matrix patch, compact build
- `prec.asteroid_score_arm64`: scorer used on the shortest-path start tree
- `prec.asteroid_score_pg_arm64`: scorer used on the pseudo-gene rescoring

The binaries used in the experiments are macOS arm64 builds. `--backend classic` of `new_cast.py` uses `asteroid_v1.0_multistart` and `asteroid_v1.0_pg` instead, and `cast.py` uses `asteroid_v1.0_start`
(built from `patches/asteroid-starting-tree.patch`, see `README.md`). The sources for the `_pg`, `lowmem` and scorer builds are not in this repository.
On another platform they have to be rebuilt first.

Pipeline modules imported at run time: `castpipe7q`, `castpipe7p`, `castpipe7f`, `castpipe10`, `castpipe`, `castpipe4`, `castpipe5`, `castpipe6`, `castpipe7`, `castlib`, `fri_fast`, `new_cast`, `fast_cal`, `fast_weights`, `metrics`.
`castlib.py` holds the tree and placement helpers that earlier versions imported from the `screen_*` experiment scripts.
