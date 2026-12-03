"""Robustness of the biological case studies (2026-11-17): Asteroid seeds and a leave-one-locus-out jackknife.

Datasets: data/full/pyron_{Iguania,Serpentes,Squamata} (pyron.py) and data/full/fish_<ORDER>_nuc (fish_v2.py), whose
original runs used Asteroid's default seed 1.
  - seed jobs: Asteroid -r 10, and the Asteroid stage of CAST from the stored ASTRID-SP and ASTRID-Cal trees, rerun
    with --seed 2..5 on all genes (the starts are deterministic). CAST keeps the higher score; a tie goes to CAST-Cal.
  - jackknife jobs: drop one locus, keep the taxa still present, recompute the matrix (onekp.matrix) and rerun
    ASTRAL-III, Asteroid -r 10 (seed 1) and two-start CAST (case_study / cast.py functions). Methods are compared
    within each replicate, on that replicate's taxa.
Scoring as in case_study.py: family and genus monophyly (groups with >= 2 retained labelled taxa) and nRF to the
published tree restricted to the retained taxa.

  python case_robust.py [WORKERS]  ->  results/full/case_robust.jsonl (one row per job; finished jobs are skipped)
"""
import csv, json, os, subprocess, sys, time
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4  # spawned workers see the argv set below
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # onekp parses argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import dendropy
import onekp, pilot, cast, case_study, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/results/full/case_robust.jsonl"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
FISH_TAX = "/tmp/rabosky2018/PFC_taxonomy.csv"
DATASETS = ["pyron_Squamata", "fish_Perciformes_nuc", "fish_Cichliformes_nuc", "pyron_Serpentes", "pyron_Iguania",
            "fish_Cyprinodontiformes_nuc", "fish_Pleuronectiformes_nuc"]  # slowest first
SEEDS = [2, 3, 4, 5]


def labels(ds):
    """id -> (family or None, genus) for the dataset's taxa."""
    rename = json.load(open(f"{HERE}/data/full/{ds}/taxa.json"))
    if ds.startswith("pyron"):
        import pyron
        fam, _ = pyron.families()
        return {i: (fam(t), t.split("_")[0]) for t, i in rename.items()}
    tax = {r["genus.species"].replace(" ", "_"): r for r in csv.DictReader(open(FISH_TAX))}
    return {i: (tax[t]["family"], tax[t]["genus"]) for t, i in rename.items()}


def groups_for(ids, lab):
    g = {"family": {}, "genus": {}}
    for k, i in enumerate(ids):
        f, gen = lab[i]
        if f:
            g["family"].setdefault(f, set()).add(k)
        g["genus"].setdefault(gen, set()).add(k)
    return {r: {n: frozenset(S) for n, S in v.items() if len(S) >= 2} for r, v in g.items()}


def restricted_reference(d, ids, out):
    ref = dendropy.Tree.get(path=f"{d}/reference.tre", schema="newick", preserve_underscores=True,
                            rooting="force-unrooted")
    ref.retain_taxa_with_labels(set(ids))
    open(out, "w").write(onekp.clean(ref) + "\n")
    return out


def score_of(prefix):
    return float(open(f"{prefix}.scores.txt").read().split()[0])


def evaluate(trees, ids, ref, groups):
    row = {}
    for m, f in trees.items():
        mono = {r: case_study.monophyly(f, ids, g) for r, g in groups.items() if g}
        row[m] = {r: (v if v == "FAIL" else v["monophyletic"]) for r, v in mono.items()} | {"nrf": onekp.nrf(f, ref, ids)}
    return row


def job(spec):
    kind, ds, x = spec
    d = f"{HERE}/data/full/{ds}"
    rd = f"{d}/rob"
    os.makedirs(rd, exist_ok=True)
    t0 = time.time()
    lab = labels(ds)
    loci = sorted(os.path.basename(p)[:-3] for p in os.listdir(d) if p.endswith(".fa"))
    if kind == "seed":
        gf = f"{d}/genes.tre"
        ids = sorted(lab)
        pre = f"{rd}/seed{x}"
        subprocess.run([ASTEROID, "-i", gf, "-p", f"{pre}.asteroid", "-r", "10", "--seed", str(x)], capture_output=True)
        trees, sc = {"asteroid": f"{pre}.asteroid.bestTree.newick"}, {"asteroid": score_of(f"{pre}.asteroid")}
        for s in ("sp", "cal"):
            subprocess.run([ASTEROID, "-i", gf, "-p", f"{pre}.cast_{s}", "-t", f"{d}/m.astrid_{s}.tre", "--seed", str(x)],
                           capture_output=True)
            trees[f"cast_{s}"], sc[f"cast_{s}"] = f"{pre}.cast_{s}.bestTree.newick", score_of(f"{pre}.cast_{s}")
        ref = f"{d}/reference.tre"
        extra = {}
    else:
        lines = [l for l in open(f"{d}/genes.tre") if l.strip()]
        assert len(lines) == len(loci), (ds, len(lines), len(loci))
        keep = [l for k, l in enumerate(lines) if k != x]
        pre = f"{rd}/jk_{loci[x]}"
        gf = f"{pre}.genes.tre"
        open(gf, "w").write("".join(keep))
        present = {l.taxon.label for t in keep for l in dendropy.Tree.get(data=t, schema="newick").leaf_node_iter()}
        ids = sorted(present)
        ref = restricted_reference(d, ids, f"{pre}.reference.tre")
        D, _ = onekp.matrix(gf, ids)
        off = ~np.eye(len(ids), dtype=bool)
        extra = {"taxa": len(ids), "missing_frac": round(float(np.isnan(D[off]).mean()), 3), "dropped": loci[x]}
        trees = {"astral": pilot.run_astral(gf, pre)}
        subprocess.run([ASTEROID, "-i", gf, "-p", f"{pre}.asteroid", "-r", "10"], capture_output=True)
        trees["asteroid"], sc = f"{pre}.asteroid.bestTree.newick", {"asteroid": score_of(f"{pre}.asteroid")}
        Dz = D.copy()
        np.fill_diagonal(Dz, 0)
        for s, fill in (("sp", lambda: cast.sp_fill(Dz)), ("cal", lambda: cast.cal_fill(Dz, ids, f"{pre}.cal"))):
            start = tf.fastme(fill(), ids, f"{pre}.astrid_{s}")
            trees[f"astrid_{s}"] = start
            trees[f"cast_{s}"], sc[f"cast_{s}"] = cast.asteroid(gf, start, f"{pre}.cast_{s}")
    pick = max(["cast_cal", "cast_sp"], key=lambda m: sc[m])  # cal first, so a tie goes to CAST-Cal
    trees["cast"] = trees[pick]
    row = {"kind": kind, "ds": ds, "x": x, "pick": pick, "asteroid_score": sc} | extra
    row["score"] = evaluate(trees, ids, ref, groups_for(ids, lab))
    row["secs"] = round(time.time() - t0)
    return row


def main():
    done = set()
    if os.path.exists(OUT):
        done = {(r["kind"], r["ds"], r["x"]) for r in map(json.loads, open(OUT))}
    jobs = []
    for ds in DATASETS:
        n = len([p for p in os.listdir(f"{HERE}/data/full/{ds}") if p.endswith(".fa")])
        jobs += [("seed", ds, s) for s in SEEDS] + [("jack", ds, k) for k in range(n)]
    jobs = [j for j in jobs if j not in done]
    print(f"{len(jobs)} jobs, {WORKERS} workers", flush=True)
    with Pool(WORKERS) as pool, open(OUT, "a") as f:
        for row in pool.imap_unordered(job, jobs):
            f.write(json.dumps(row) + "\n")
            f.flush()
            print(json.dumps({k: row[k] for k in ("kind", "ds", "x", "pick", "secs")}), flush=True)


if __name__ == "__main__":
    main()
