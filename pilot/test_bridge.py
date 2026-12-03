"""Test bridging quartet weights and amalgamation tools on the c=4, minimal-backbone condition."""
import itertools, json, os, random, re, subprocess, sys, time
from math import comb
import numpy as np
import dendropy
from dendropy.calculate import treecompare
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot

P = pilot.P
WQFM_CAP = 900  # seconds

def gene_presence(gt_file, taxa):
    idx = {t: i for i, t in enumerate(taxa)}
    rows = []
    for line in open(gt_file):
        g = np.zeros(len(taxa), dtype=bool)
        for t in re.findall(r"[(,](t\d+)", line):
            g[idx[t]] = True
        rows.append(g)
    return np.array(rows)  # genes x taxa

def full_quartets(D, N):
    n = len(D)
    Q = np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(n), 4)),
                    dtype=np.int16).reshape(-1, 4)
    a, b, c, d = Q.T
    S = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    full = ~np.isnan(S).any(axis=1)
    Q, S = Q[full], S[full]
    a, b, c, d = Q.T
    Nm = np.stack([N[a, b], N[c, d], N[a, c], N[b, d], N[a, d], N[b, c]], axis=1).min(axis=1)
    Ss = np.sort(S, axis=1)
    return Q, np.argmin(S, axis=1), Ss[:, 1] - Ss[:, 0], Nm

def bridge_multiplier(Q, G):
    """Sum over genes containing all four taxa of 1/C(n_g, 4): each gene gets equal total weight."""
    per_gene = np.array([1 / comb(int(n), 4) if n >= 4 else 0.0 for n in G.sum(axis=1)])
    m = np.zeros(len(Q))
    for start in range(0, len(Q), 20000):
        q = Q[start:start + 20000]
        inside = G[:, q[:, 0]] & G[:, q[:, 1]] & G[:, q[:, 2]] & G[:, q[:, 3]]  # genes x quartets
        m[start:start + 20000] = per_gene @ inside
    return m

def write_wqrts(path, Q, topo, w, taxa):
    pairs = np.array([[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]])
    keep = w > 0
    Qo = np.take_along_axis(Q[keep], pairs[topo[keep]], axis=1)
    T = np.array(taxa)
    with open(path, "w") as f:
        for (i, j, k, l), x in zip(Qo, w[keep] / w[keep].max() * 1e6):
            f.write(f"(({T[i]},{T[j]}),({T[k]},{T[l]}));{x:.6g}\n")
    return int(keep.sum())

def run(cmd, timeout=None):
    t = time.time()
    try:
        subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, timeout=timeout)
        return time.time() - t
    except subprocess.TimeoutExpired:
        return None

def score(sfile, est):
    tns = dendropy.TaxonNamespace()
    s = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick",
                          taxon_namespace=tns, rooting="force-unrooted")
    e = dendropy.Tree.get(path=est, schema="newick", taxon_namespace=tns, rooting="force-unrooted")
    s.encode_bipartitions(); e.encode_bipartitions()
    fp, fn = treecompare.false_positives_and_negatives(s, e)
    return {"nRF": round((fp + fn) / (2 * 97), 3), "FN": fn, "FP": fp}

def main():
    rng = random.Random(581)
    out = []
    for rep in (1, 2):
        sfile = f"{P}/sp/{rep}/s_tree.trees"
        stree = dendropy.Tree.get(data=pilot.strip_species(open(sfile).read()), schema="newick")
        taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
        if not os.path.exists(f"{P}/data/{rep}/aln/g{pilot.NGENES}.json"):
            pilot.simulate_alignments(rep)
        pilot.presence(stree, taxa, "uniform40", rng)  # keep the rng stream identical to pilot.main
        pres, sizes = pilot.presence(stree, taxa, (4, 0), rng)
        gts = pilot.gene_trees(rep, "c4_b0", pres)
        for kind, gt in gts.items():
            pre = f"{P}/data/{rep}/c4_b0/{kind}"
            D, N = pilot.internode_matrix(gt, taxa)
            off = ~np.eye(len(taxa), dtype=bool)
            row = {"rep": rep, "gt": kind, "clades": sizes, "density": round(float(np.mean(~np.isnan(D[off]))), 3)}
            base = pilot.distance_methods(D, N, taxa, pre)
            base["astral"] = pilot.run_astral(gt, pre)
            row["baselines"] = {m: score(sfile, f) if f else "FAIL" for m, f in base.items()}
            Q, topo, gap, Nm = full_quartets(D, N)
            m = bridge_multiplier(Q, gene_presence(gt, taxa))
            weights = {"base": gap * Nm, "bridge": gap * m}
            row["n_full_quartets"] = int(len(Q))
            row["n_no_shared_gene"] = int((m == 0).sum())
            for wname, w in weights.items():
                qf = f"{pre}.{wname}.wqrts"
                row[f"{wname}_written"] = write_wqrts(qf, Q, topo, w, taxa)
                runs = {
                    "wqfm": (f"java -Xmx16g -jar {pilot.WQFM} -i {qf} -o {pre}.{wname}.wqfm.tre", WQFM_CAP),
                    "tqmc_n2": (f"{P}/bin/tree-qmc-q -i {qf} --quartets -o {pre}.{wname}.tqmc_n2.tre", None),
                    "tqmc_n0": (f"{P}/bin/tree-qmc-q -i {qf} --quartets --norm_atax 0 -o {pre}.{wname}.tqmc_n0.tre", None),
                }
                for tool, (cmd, cap) in runs.items():
                    secs = run(cmd, cap)
                    key = f"{wname}+{tool}"
                    row[key] = ({"timeout": cap} if secs is None
                                else {**score(sfile, f"{pre}.{wname}.{tool}.tre"), "sec": round(secs, 1)})
                os.remove(qf)
            out.append(row); print(json.dumps(row), flush=True)
    json.dump(out, open(f"{P}/test_bridge_results.json", "w"), indent=1)

if __name__ == "__main__":
    main()
