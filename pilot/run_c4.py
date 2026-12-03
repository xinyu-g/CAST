"""Focused pilot: uniform control and c=4 for both replicates.

Methods: NJ*/BioNJ*/MVR*/FastME (ape) on the internode matrix, ASTRAL, wASTRID (real ASTRID
procedure), and the quartet method amalgamated with wQMC (Docker) and TREE-QMC n0.
"""
import json, os, random, re, subprocess, sys, time
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot, test_bridge as tb, run_wqmc as rw

P = pilot.P

def timed_run(cmd, timeout=None):
    t = time.time()
    try:
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
        return (time.time() - t) if r.returncode == 0 else None
    except subprocess.TimeoutExpired:
        return None

def wqmc(Q, topo, w, taxa, out):
    q = f"{rw.WQMC_DIR}/run.q"
    rw.write_wqmc(q, Q, topo, w)
    secs = timed_run(f"docker run --rm --platform linux/amd64 -v {rw.WQMC_DIR}:/w -w /w ubuntu:22.04 "
                     f"./max-cut-tree qrtt=run.q weights=on otre=run.tre", timeout=1800)
    os.remove(q)
    if secs is None: return None
    txt = re.sub(r"(?<=[(,])(\d+)(?=[),])", lambda m: taxa[int(m.group(1))], open(f"{rw.WQMC_DIR}/run.tre").read())
    open(out, "w").write(txt)
    return secs

def main():
    rng = random.Random(581)  # same stream as test_bridge: uniform then c=4 for each replicate
    for rep in (1, 2):
        sfile = f"{P}/sp/{rep}/s_tree.trees"
        stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
        taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
        if not os.path.exists(f"{P}/data/{rep}/aln/g{pilot.NGENES}.json"):
            pilot.simulate_alignments(rep)
        for cond in ("uniform40", (4, 0)):
            out = pilot.presence(stree, taxa, cond, rng)
            pres, sizes = out if isinstance(out, tuple) else (out, None)
            cname = "uniform40" if cond == "uniform40" else "c4_b0"
            gts = pilot.gene_trees(rep, cname, pres)
            for kind, gt in gts.items():
                pre = f"{P}/data/{rep}/{cname}/{kind}"
                D, N = pilot.internode_matrix(gt, taxa)
                off = ~np.eye(len(taxa), dtype=bool)
                row = {"rep": rep, "cond": cname, "gt": kind, "clades": sizes,
                       "density": round(float(np.mean(~np.isnan(D[off]))), 3)}
                trees, secs = dict(pilot.distance_methods(D, N, taxa, pre)), {}
                trees["astral"] = pilot.run_astral(gt, pre)
                secs["wastrid"] = timed_run(f"{P}/bin/wastrid -i {gt} --preset vanilla -o {pre}.wastrid.tre")
                trees["wastrid"] = f"{pre}.wastrid.tre" if secs["wastrid"] is not None else None
                Q, topo, gap, Nm = tb.full_quartets(D, N)
                row["n_full_quartets"] = int(len(Q))
                secs["q_wqmc"] = wqmc(Q, topo, gap * Nm, taxa, f"{pre}.q_wqmc.tre")
                trees["q_wqmc"] = f"{pre}.q_wqmc.tre" if secs["q_wqmc"] is not None else None
                qf = f"{pre}.q.wqrts"
                tb.write_wqrts(qf, Q, topo, gap * Nm, taxa)
                secs["q_tqmc_n0"] = timed_run(f"{P}/bin/tree-qmc-q -i {qf} --quartets --norm_atax 0 -o {pre}.q_tqmc_n0.tre", 1800)
                trees["q_tqmc_n0"] = f"{pre}.q_tqmc_n0.tre" if secs["q_tqmc_n0"] is not None else None
                os.remove(qf)
                row["nRF"] = {m: (tb.score(sfile, f)["nRF"] if f else "FAIL") for m, f in trees.items()}
                row["sec"] = {k: (round(v, 1) if v is not None else None) for k, v in secs.items()}
                print(json.dumps(row), flush=True)

if __name__ == "__main__":
    main()
