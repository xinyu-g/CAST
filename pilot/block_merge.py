"""Block-merge: run (fixed) ASTRID-2 separately on each study's gene trees, then merge the block trees.

A block is one source study (the backbone or a clade study); its genes share one taxon sampling, so
its internode matrix is not mixed across differently sampled genes. Block trees are merged without
distances: (a) ASTRAL run on the block trees as a supertree method, (b) wQMC on the quartets the
block trees display (summed over blocks).
"""
import glob, json, os, random, subprocess, sys, time
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot, grid, qmethod as qm, hybrid as hy, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def parse_cond(cond):
    c, b = cond[1:].split("_b")
    return int(c), (float(b) if b != "0" else 0)

def blocks_for(ils, rep, cond, kind, taxa, stree):
    """Return {block name: list of gene-tree newick strings} for one dataset."""
    pres, _ = grid.presence(stree, taxa, parse_cond(cond), random.Random(f"{ils}-{rep}-{cond}"))
    kept = [g for g, keep in pres.items() if len(keep) >= 4]  # same rule as pilot.gene_trees
    lines = [l.strip() for l in open(f"{HERE}/data/{ils}_{rep}/{cond}/{kind}.tre") if l.strip()]
    assert len(lines) == len(kept), (len(lines), len(kept))
    nstudies = parse_cond(cond)[0]
    # gene g < BACKBONE_GENES is a backbone gene; the rest rotate over the clade studies (grid.presence)
    blocks = {}
    for g, line in zip(kept, lines):
        name = "backbone" if g < pilot.BACKBONE_GENES else f"study{(g - pilot.BACKBONE_GENES) % nstudies}"
        blocks.setdefault(name, []).append(line)
    return blocks

def block_trees(blocks, workdir):
    out = {}
    for name, trees in blocks.items():
        gt = f"{workdir}/{name}.genes.tre"
        open(gt, "w").write("\n".join(trees) + "\n")
        dest = f"{workdir}/{name}.astrid2p.tre"
        if grid.run_astrid2(grid.ASTRID2["astrid2p"], gt, dest) is not None:
            out[name] = dest
    return out

def merge_astral(trees, dest):
    inp = dest + ".in"
    open(inp, "w").write("".join(open(t).read().strip() + "\n" for t in trees.values()))
    r = subprocess.run(f"{pilot.ASTRAL3} -i {inp} -o {dest}", shell=True, capture_output=True, text=True)
    return dest if r.returncode == 0 else None

def merge_wqmc(trees, taxa, dest):
    idx = {t: i for i, t in enumerate(taxa)}
    acc = {}
    for path in trees.values():
        t = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
        labs = sorted(x.taxon.label for x in t.leaf_node_iter())
        F = hy.tree_internode_matrix(path, labs)
        Q = qm.all_quartets(len(labs))
        a, b, c, d = Q.T
        S = np.stack([F[a, b] + F[c, d], F[a, c] + F[b, d], F[a, d] + F[b, c]], axis=1)
        Ss = np.sort(S, axis=1)
        res = Ss[:, 1] > Ss[:, 0]
        g = np.array([idx[x] for x in labs])
        for q, tp in zip(g[Q[res]], np.argmin(S[res], axis=1)):
            key = (tuple(q), int(tp))
            acc[key] = acc.get(key, 0) + 1
    if not acc:
        return None
    Qa = np.array([k[0] for k in acc], dtype=np.int16)
    topo = np.array([k[1] for k in acc])
    w = np.array(list(acc.values()), dtype=float)
    # quartet rows must be sorted as in all_quartets so topology indices keep their meaning
    assert (np.diff(Qa, axis=1) > 0).all()
    qm.run_wqmc_batch({"merge": (Qa, topo, w, dest)}, taxa)
    return dest if os.path.exists(dest) else None

def main():
    rows = []
    for path in sorted(glob.glob(f"{HERE}/results/grid/*.json")):
        r = json.load(open(path))
        if r["rep"] > 3 or r["cond"] == "uniform40":
            continue
        ils, rep, cond, kind = r["ils"], r["rep"], r["cond"], r["gt"]
        sfile = grid.species_tree_file(ils, rep)
        stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
        taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
        work = f"{HERE}/data/{ils}_{rep}/{cond}/blocks_{kind}"
        os.makedirs(work, exist_ok=True)
        t0 = time.time()
        bt = block_trees(blocks_for(ils, rep, cond, kind, taxa, stree), work)
        m_astral = merge_astral(bt, f"{work}/merge_astral.tre")
        m_wqmc = merge_wqmc(bt, taxa, f"{work}/merge_wqmc.tre")
        sc = lambda f: tb.score(sfile, f)["nRF"] if f else "FAIL"
        row = {"ils": ils, "rep": rep, "cond": cond, "gt": kind, "density": r["density"],
               "n_blocks": len(bt), "secs": round(time.time() - t0, 1),
               "block_astral": sc(m_astral), "block_wqmc": sc(m_wqmc),
               "astral": r["score"]["astral"]["nRF"], "astrid2p": r["score"]["astrid2p"]["nRF"],
               "bionjs": r["score"]["bionjs"]["nRF"] if r["score"]["bionjs"] != "FAIL" else "FAIL"}
        rows.append(row); print(json.dumps(row), flush=True)
    json.dump(rows, open(f"{HERE}/results/block_merge.json", "w"), indent=1)

if __name__ == "__main__":
    main()
