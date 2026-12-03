"""Resumable grid runner for the study-combination experiments.

One dataset = (ILS level, replicate, condition, gene-tree kind). Each writes
results/grid/<ils>_<rep>_<cond>_<kind>.json and is skipped if that file exists.

Usage:
  python grid.py simphy                         # simulate species/gene trees for both ILS levels
  python grid.py run --ils mod,high --reps 4-13 [--conds all] [--kinds true,est]
"""
import argparse, json, os, random, re, shutil, subprocess, sys, time
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot, qmethod as qm, test_bridge as tb, corrected as co

HERE = pilot.P
ILS = {"mod": 2_000_000, "high": 500_000}  # species tree height in generations (ASTRAL-II style)
NREPS = 13                                  # replicates 1-3 are the dev set, 4-13 the evaluation set
CONDS = ["uniform40"] + [(c, b) for c in (2, 4, 8) for b in (0, 0.3, 0.6)]
# Clade-based model of Nute et al. (2018): each incomplete gene keeps one random clade of 5 to 92% of
# the taxa (their 5-24 of 26); the other genes stay complete. nute95/nute55 = % of genes incomplete.
NUTE_CONDS = ["nute95", "nute55"]
# Locus sharing between studies: each clade-study locus is also used by one other, random clade study with
# probability o (that study sequences it for its own taxa). Minimal backbone only; o = 0 is (c, 0).
OVERLAP_CONDS = [(c, 0, o) for c in (4, 8) for o in (0.02, 0.05, 0.1)]
OUT = f"{HERE}/results/grid"
# ASTRID-2 at commit 8aca500 (release builds since Nov 2021 share its fill-in bug) and the same code with
# the observed entries kept when missing ones are filled in (patches/astrid2-build-and-fill-in.patch)
ASTRID2 = {"astrid2": f"{HERE}/bin/ASTRID-linux-arm64", "astrid2p": f"{HERE}/bin/ASTRID-patched-linux-arm64"}
# bug fix plus --calibrate (patches/astrid2-fix-and-calibrate.patch): missing entries are filled with
# a + b * tree distance, fitted to the observed entries by least squares
ASTRID2_CALIB = (f"{HERE}/bin/ASTRID-calib-linux-arm64", ["--calibrate"])

def cname(cond):
    if isinstance(cond, str):
        return cond
    return f"c{cond[0]}_b{cond[1]}" + (f"_o{cond[2]}" if len(cond) == 3 else "")

def simphy():
    for ils, height in ILS.items():
        out = f"{HERE}/sp_{ils}"
        if os.path.exists(f"{out}/{NREPS}/g_trees200.trees"):
            continue
        shutil.rmtree(out, ignore_errors=True)
        subprocess.run(f"{HERE}/bin/simphy -rs {NREPS} -rl F:200 -rg 1 -sl F:100 -sb F:0.000001 -st F:{height} "
                       f"-si F:1 -sp F:200000 -su LN:-17.27461,0.6931472 -hs LN:1.5,1 -hl LN:1.2,1 -hg LN:1.4,1 "
                       f"-cs {581 + height // 1000} -o sp_{ils} -v 1 -ot 0 -op 1",
                       shell=True, check=True, cwd=HERE, capture_output=True)

def species_tree_file(ils, rep):
    return f"{HERE}/sp_{ils}/{rep:02d}/s_tree.trees"

def simulate_alignments(ils, rep):
    key = f"{ils}_{rep}"
    out = f"{HERE}/data/{key}/aln"
    if os.path.exists(f"{out}/g{pilot.NGENES}.json"):
        return key
    os.makedirs(out, exist_ok=True)
    seed0 = (0 if ils == "mod" else 500_000) + rep * 1000
    for g in range(1, pilot.NGENES + 1):
        tre = pilot.strip(open(f"{HERE}/sp_{ils}/{rep:02d}/g_trees{g:03d}.trees").read())
        open(f"{out}/g{g}.tre", "w").write(tre)
        r = pilot.sh(f"seq-gen -mGTR -r 1.0 2.0 1.0 1.0 2.0 1.0 -f 0.3 0.2 0.2 0.3 -a 1.0 -g 4 "
                     f"-l {pilot.NSITES} -or -q -z {seed0 + g} < {out}/g{g}.tre")
        seqs = dict(line.split() for line in r.stdout.strip().split("\n")[1:])
        json.dump(seqs, open(f"{out}/g{g}.json", "w"))
    return key

def run_astrid2(binary, gt, out, extra=()):
    """ASTRID-2 default (UPGMA*, FastME+NNI, FastME+SPR) in an arm64 Ubuntu 20.04 container."""
    if not os.path.exists(binary):
        return None
    t = time.time()
    rel = lambda p: os.path.relpath(p, HERE)
    r = subprocess.run(["docker", "run", "--rm", "--platform", "linux/arm64", "-v", f"{os.path.realpath(HERE)}:/w", "-w", "/w",
                        "ubuntu:20.04", f"/w/{rel(binary)}", "-i", rel(gt), "-o", rel(out), *extra],
                       capture_output=True, text=True)
    return (time.time() - t) if r.returncode == 0 and os.path.exists(out) else None

def cut_groups(stree, c, min_size=pilot.MIN_CLADE):
    """Split the tree into up to c taxon groups of at least min_size taxa.

    Each group has a core node that can still be split. A split whose smaller child has fewer
    than min_size taxa keeps that child in the group and moves the core to the larger child, so
    small early-diverging lineages are sampled by the study of their nearest larger clade.
    """
    groups = [(stree.seed_node, [])]  # (core node, extra leaf labels)
    def leaves(node):
        return [l.taxon.label for l in node.leaf_nodes()]
    while len(groups) < c:
        splittable = [g for g in groups if len(g[0].leaf_nodes()) >= 2 * min_size and not g[0].is_leaf()]
        if not splittable:
            break
        core, extra = max(splittable, key=lambda g: len(g[0].leaf_nodes()))
        groups.remove((core, extra))
        kids = sorted(core.child_nodes(), key=lambda k: len(k.leaf_nodes()), reverse=True)
        big, rest = kids[0], kids[1:]
        small = [k for k in rest if len(k.leaf_nodes()) < min_size]
        large = [k for k in rest if len(k.leaf_nodes()) >= min_size]
        extra = extra + [t for k in small for t in leaves(k)]
        groups.append((big, extra))
        groups += [(k, []) for k in large]
    return [leaves(core) + extra for core, extra in groups]

def presence(stree, taxa, cond, rng):
    """Like pilot.presence, but with cut_groups so every clade study has at least MIN_CLADE taxa."""
    if cond == "uniform40":
        return {g: {t for t in taxa if rng.random() >= 0.4} for g in range(pilot.NGENES)}
    if cond in NUTE_CONDS:
        frac = int(cond[4:]) / 100
        n = len(taxa)
        clades = [sorted(l.taxon.label for l in nd.leaf_nodes()) for nd in stree.preorder_node_iter()
                  if 5 <= len(nd.leaf_nodes()) <= round(0.92 * n)]
        incomplete = set(rng.sample(range(pilot.NGENES), round(frac * pilot.NGENES)))
        return {g: (set(rng.choice(clades)) if g in incomplete else set(taxa)) for g in range(pilot.NGENES)}
    c, b = cond[:2]
    o = cond[2] if len(cond) == 3 else None
    sets = [sorted(S) for S in cut_groups(stree, c)]
    pdm = stree.phylogenetic_distance_matrix()
    lab = {t.label: t for t in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):  # clade study + 2 outgroups from the closest other group
        others = [(pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i]
        out = set(rng.sample(sets[min(others)[1]], 2)) if others else set()
        studies.append(set(S) | out)
    backbone = set()
    for S in sets:
        k = 2 if b == 0 else max(2, round(b * len(S)))
        backbone |= set(rng.sample(S, min(k, len(S))))
    pres = {}
    for g in range(pilot.NGENES):
        if g < pilot.BACKBONE_GENES:
            study = backbone
        else:
            s = (g - pilot.BACKBONE_GENES) % len(studies)
            study = studies[s]
            if o is not None and rng.random() < o:  # another study also sequenced this locus
                study = study | studies[rng.choice([k for k in range(len(studies)) if k != s])]
        pres[g] = {t for t in sorted(study) if rng.random() >= pilot.DROPOUT}
    return pres, [len(S) for S in sets]

def timed(cmd):
    t = time.time()
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return (time.time() - t) if r.returncode == 0 else None

def run_dataset(ils, rep, cond, kinds, tol, pw):
    todo = [k for k in kinds if not os.path.exists(f"{OUT}/{ils}_{rep}_{cname(cond)}_{k}.json")]
    if not todo:
        return
    sfile = species_tree_file(ils, rep)
    stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    key = simulate_alignments(ils, rep)
    rng = random.Random(f"{ils}-{rep}-{cname(cond)}")  # independent, reproducible stream per dataset
    out = presence(stree, taxa, cond, rng)
    pres, sizes = out if isinstance(out, tuple) else (out, None)
    t0 = time.time()
    gts = pilot.gene_trees(key, cname(cond), pres)
    gt_secs = time.time() - t0
    ddir = f"{HERE}/data/{key}/{cname(cond)}"
    for f in os.listdir(ddir):  # keep only the combined gene-tree files
        if re.match(r"g\d+\.(fa|ft\.tre)$", f):
            os.remove(f"{ddir}/{f}")
    for kind in todo:
        gt, pre = gts[kind], f"{ddir}/{kind}"
        D, N = pilot.internode_matrix(gt, taxa)
        off = ~np.eye(len(taxa), dtype=bool)
        row = {"ils": ils, "rep": rep, "cond": cname(cond), "gt": kind, "clades": sizes,
               "density": round(float(np.mean(~np.isnan(D[off]))), 4),
               "fasttree_secs": round(gt_secs, 1) if kind == "est" else None}
        trees, secs = {}, {}
        t = time.time(); trees.update(pilot.distance_methods(D, N, taxa, pre)); secs["ape_all"] = time.time() - t
        t = time.time(); trees["astral"] = pilot.run_astral(gt, pre); secs["astral"] = time.time() - t
        for name, binary in ASTRID2.items():
            secs[name] = run_astrid2(binary, gt, f"{pre}.{name}.tre")
            trees[name] = f"{pre}.{name}.tre" if secs[name] is not None else None
        secs["astrid2cal"] = run_astrid2(ASTRID2_CALIB[0], gt, f"{pre}.astrid2cal.tre", ASTRID2_CALIB[1])
        trees["astrid2cal"] = f"{pre}.astrid2cal.tre" if secs["astrid2cal"] is not None else None
        if trees["astrid2p"]:  # calibrated fill from the fixed ASTRID-2 tree, then FastME (corrected.py, variant U)
            t = time.time()
            M, _ = co.node_branches(trees["astrid2p"], taxa)
            built = co.build_trees(D, M.sum(axis=0).reshape(len(taxa), len(taxa)), taxa, f"{pre}.calfill")
            secs["calfill"] = time.time() - t
            trees["calfill"] = built["fillfme"]
        secs["wastrid"] = timed(f"{HERE}/bin/wastrid -i '{gt}' --preset vanilla -o '{pre}.wastrid.tre'")
        trees["wastrid"] = f"{pre}.wastrid.tre" if secs["wastrid"] is not None else None
        jobs = {}
        for name, kw in (("q_full", {}), ("q_part", {"partial": True, "tol": tol, "partial_weight": pw})):
            Q, topo, w, st = qm.quartets(D, N, **kw)
            row[name + "_stats"] = st
            jobs[name] = (Q, topo, w, f"{pre}.{name}.tre")
        for name, s in qm.run_wqmc_batch(jobs, taxa).items():
            secs[name] = s
            trees[name] = f"{pre}.{name}.tre" if s is not None else None
        row["score"] = {m: (tb.score(sfile, f) if f else "FAIL") for m, f in trees.items()}
        row["secs"] = {k: (round(v, 2) if v is not None else None) for k, v in secs.items()}
        row["partial_params"] = {"tol": tol, "partial_weight": pw}
        np.savez_compressed(f"{pre}.matrix.npz", D=D, N=N, taxa=np.array(taxa))
        os.makedirs(OUT, exist_ok=True)
        json.dump(row, open(f"{OUT}/{ils}_{rep}_{cname(cond)}_{kind}.json", "w"))
        print(json.dumps({k: row[k] for k in ("ils", "rep", "cond", "gt", "density")} |
                         {"nRF": {m: (v["nRF"] if v != "FAIL" else v) for m, v in row["score"].items()}}), flush=True)

def parse_range(s):
    out = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["simphy", "run"])
    ap.add_argument("--ils", default="mod,high")
    ap.add_argument("--reps", default="4-13")
    ap.add_argument("--conds", default="all")
    ap.add_argument("--kinds", default="true,est")
    ap.add_argument("--tol", type=float, default=0.25)  # locked after tune_partial rounds 1-2
    ap.add_argument("--pw", type=float, default=1.0)
    a = ap.parse_args()
    if a.cmd == "simphy":
        simphy(); return
    conds = CONDS if a.conds == "all" else [c for c in CONDS + NUTE_CONDS + OVERLAP_CONDS if cname(c) in a.conds.split(",")]
    for ils in a.ils.split(","):
        for rep in parse_range(a.reps):
            for cond in conds:
                run_dataset(ils, rep, cond, a.kinds.split(","), a.tol, a.pw)

if __name__ == "__main__":
    main()
