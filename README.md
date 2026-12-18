# CAST: Completion-Assisted Species Tree search

CAST estimates a species tree from gene trees whose taxon sets differ, as when studies of different taxa and loci
are combined. CAST averages internode distances over the gene trees into a taxon-by-taxon matrix, fills the pairs of
taxa that share no gene in two ways, and builds a starting tree from each filled matrix. A tree search from each
starting tree then scores candidate trees against each gene tree separately, and CAST returns the better of the two
resulting trees.

## Method

The matrix entry for two taxa is the mean internode distance between them over the gene trees that contain both. The
two fills differ in how they treat a missing pair.

- **Shortest-path fill.** A missing pair gets the length of the shortest path between the two taxa through observed
  pairs, or twice the largest entry when no path exists.
- **Calibrated fill.** UPGMA\* gives a tree on the observed entries, a least-squares line relates observed entries
  to internode distances in that tree, and each missing pair gets the fitted value, with negative values set to zero.

CAST uses FastME to build a starting tree from each filled matrix. On a complete matrix the two fills coincide, and
CAST runs a single search.

## Requirements

- Python 3.11 with `dendropy` and `numpy`
- R with the `ape` package, called through `Rscript` to run FastME
- Asteroid v1.0 with the starting-tree option added by `pilot/patches/asteroid-starting-tree.patch`

The experiments in the report also use ASTRAL-III, ASTRAL-IV, FastTree and ASTRID-2. Each script's header names the
tools that script calls.

### Building Asteroid

```sh
git clone --recursive https://github.com/BenoitMorel/Asteroid.git
cd Asteroid
git checkout 1.0
git submodule update --init --recursive
git apply <path to CAST>/pilot/patches/asteroid-starting-tree.patch
./install.sh
cp build/bin/asteroid <path to CAST>/pilot/bin/asteroid_v1.0_start
```

`cast.py` expects the binary at `pilot/bin/asteroid_v1.0_start`.

## Running the gene-tree pipeline

```sh
pilot/run_castpipe.sh <gene trees> <output prefix> [--two-study] [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
```

The script checks the tools listed in `pilot/DEPENDENCIES.md` (Python packages, R with `ape`, the Asteroid binaries in
`pilot/bin`) and runs `pilot/castpipe7q.py`. It writes `<prefix>.tree`, `<prefix>.pipe.json` and `<prefix>.partial.json`.

## Running CAST

```sh
python pilot/cast.py <gene trees> <output prefix>
```

The gene-tree file holds one Newick tree per line. CAST writes the final tree to `<prefix>.cast.tre` and the scores
of both searches, with the chosen starting tree, to `<prefix>.cast.json`. The filled matrices and starting trees are
kept as `<prefix>.{sp,cal}.{csv,tre}`.

## Reproducing the report

The repository holds no raw data, and every dataset is public.

| Data | Source |
|---|---|
| NJMerge simulations (101 and 1001 taxa) | Illinois Data Bank, doi:10.13012/B2IDB-1424746_V1 |
| ASTRAL-II simulations (201 taxa and the scaling series) | Dryad, doi:10.6076/D10C7C |
| Squamate supermatrix | Dryad, doi:10.5061/dryad.82h0m |
| Web of Life bacterial genome skims | Zenodo, doi:10.5281/zenodo.6975011 |
| Other biological supermatrices | Supplementary Table S6 of the report |

Each script's header gives its usage, and its results go to `pilot/results/full/`, which holds the results used in
the report.

| Report section | Scripts |
|---|---|
| Accuracy under study combination | `njm_genes.py`, `njm_v2.py` |
| Other missingness patterns | `njm_random_studies.py`, `njm_fragmentary.py`, `njm_clade.py`, `cal1_all.py` |
| More genes and more taxa | `njm_genes.py`, `astral2_cast.py`, `astral2_scale.py`, `njm1000_pilot.py` |
| Biological datasets | `case_study.py`, `pyron.py`, `fish_v2.py`, `case_robust.py`, `case_robust_extra.py` |
| Running time of CAST (supplement) | `timing.py`, `retime_stage1.py` |
| Genome skims (supplement) | `skims/bac10_saturation.py` |
| Statistics and tables | `report_stats.py`, `report_tables.py` |
| Figures | `report_figures.ipynb`, one cell per figure |

## Layout

| Path | Contents |
|---|---|
| `pilot/cast.py` | CAST |
| `pilot/` | experiment drivers, metrics (`metrics.py`) and the report scripts |
| `pilot/skims/` | genome-skim experiments |
| `pilot/patches/` | patches against Asteroid v1.0 and ASTRID-2 |
| `pilot/results/full/` | results as JSON, with Markdown summaries |
