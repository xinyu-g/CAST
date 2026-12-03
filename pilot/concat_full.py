"""Step 5 concatenation (supermatrix ML) for the SimPhy grid and the Upham orders.

SimPhy: for every (ILS, evaluation replicate, condition) of simphy_full.py, the retained taxa of every gene with at
least four taxa are concatenated, with gaps for absent taxa (the pilot's concat.fa is reused when it exists, since
the presence is the same). FastTreeMP (GTR+Gamma) runs on all of them; IQ-TREE 2 (GTR+G, standard search) runs on
replicate 4 of both ILS levels. Trees are scored as in simphy_full.py.
Upham: the per-locus alignments written by upham.py are concatenated; FastTree and IQ-TREE run on each order, and
family monophyly and the nRF to every summary method's tree are recorded.

  python concat_full.py simphy <reps, e.g. 4-13>
  python concat_full.py iqtree <reps, e.g. 4>
  python concat_full.py upham <dir containing Data_S2_geneTree_files/> ORDER ...
"""
import glob, json, os, subprocess, sys, time
if len(sys.argv) > 2:  # pool workers are spawned with the rewritten argv and read the mode from the environment
    os.environ["CONCAT_MODE"] = sys.argv[1]
    sys.argv = [sys.argv[0]] + sys.argv[2:]
MODE = os.environ["CONCAT_MODE"]
from multiprocessing import Pool
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, metrics, onekp, simphy_full as sf

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/data/full/simphy_concat"

def supermatrix(ils, rep, cond, taxa):
    pilot_fa = f"{HERE}/data/{ils}_{rep}/{cond}/concat.fa"
    if os.path.exists(pilot_fa):
        return pilot_fa
    out = f"{OUT}/{ils}_{rep}_{cond}/concat.fa"
    if os.path.exists(out):
        return out
    pres = json.load(open(f"{sf.OUT}/presence/{ils}_{rep}_{cond}.json"))
    rows = {t: [] for t in taxa}
    for g in sorted(pres, key=int):
        keep = set(pres[g])
        if len(keep) < 4:
            continue
        seqs = json.load(open(f"{HERE}/data/{ils}_{rep}/aln/g{int(g) + 1}.json"))
        L = len(next(iter(seqs.values())))
        for t in taxa:
            rows[t].append(seqs[t] if t in keep else "-" * L)
    open(out, "w").write("".join(f">{t}\n{''.join(rows[t])}\n" for t in taxa))
    return out

def score(ils, rep, cond, tree, d, taxa):
    stree = sf.species(ils, rep)
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(stree) + "\n")
    groups = grid.cut_groups(stree, int(cond[1]) if cond.startswith("c") else 2)
    return metrics.score(tree, sfile, taxa, groups)

def simphy_one(job):
    ils, rep, cond, method = job
    d = f"{OUT}/{ils}_{rep}_{cond}"
    os.makedirs(d, exist_ok=True)
    rf = f"{d}/{method}.json"
    if os.path.exists(rf):
        return json.load(open(rf))
    taxa = sorted(l.taxon.label for l in sf.species(ils, rep).leaf_node_iter())
    fa = supermatrix(ils, rep, cond, taxa)
    t = time.time()
    if method == "fasttree":
        tree = f"{d}/fasttree.tre"
        pilot_tree = fa.replace(".fa", ".fasttree.tre")
        if fa.startswith(f"{HERE}/data/{ils}_{rep}/") and metrics.ok(pilot_tree):
            open(tree, "w").write(open(pilot_tree).read())  # same supermatrix and command as the pilot
        else:
            subprocess.run(f"FastTreeMP -nt -gtr -gamma -quiet '{fa}' > '{tree}'", shell=True, capture_output=True,
                           env={**os.environ, "OMP_NUM_THREADS": "2"})
    else:
        subprocess.run(["iqtree", "-s", fa, "-m", "GTR+G", "-T", "8", "--prefix", f"{d}/iqtree", "-redo", "-quiet"],
                       capture_output=True)
        tree = f"{d}/iqtree.treefile"
    row = {"ils": ils, "rep": rep, "cond": cond, "method": method, "secs": round(time.time() - t, 1),
           "score": score(ils, rep, cond, tree, d, taxa) if metrics.ok(tree) else "FAIL"}
    json.dump(row, open(rf, "w"), indent=1)
    print(json.dumps(row | {"score": row["score"] if row["score"] == "FAIL" else row["score"]["nRF"]}), flush=True)
    return row

def upham_one(order):
    import upham
    d = f"{HERE}/data/full/upham_{order}"
    loci = sorted(f for f in glob.glob(f"{d}/*.fa") if not f.endswith("concat.fa"))
    alns = [dict(zip(*[iter(x.strip() for x in open(f) if x.strip())] * 2)) for f in loci]
    alns = [{k[1:]: v for k, v in a.items()} for a in alns]
    ids = sorted(set().union(*alns))
    fa = f"{d}/concat.fa"
    open(fa, "w").write("".join(f">{t}\n" + "".join(a.get(t, "-" * len(next(iter(a.values())))) for a in alns) + "\n"
                                for t in ids))
    row = json.load(open(f"{HERE}/results/full/upham_{order}.json"))
    found = {}
    t = time.time()
    subprocess.run(f"FastTreeMP -nt -gtr -gamma -quiet '{fa}' > '{d}/concat.fasttree.tre'", shell=True, capture_output=True)
    found["concat_fasttree"] = f"{d}/concat.fasttree.tre"; row["secs"]["concat_fasttree"] = round(time.time() - t, 1)
    t = time.time()
    subprocess.run(["iqtree", "-s", fa, "-m", "GTR+G", "-T", "8", "--prefix", f"{d}/concat.iqtree", "-redo", "-quiet"],
                   capture_output=True)
    found["concat_iqtree"] = f"{d}/concat.iqtree.treefile"; row["secs"]["concat_iqtree"] = round(time.time() - t, 1)
    # families as in upham.run: renamed ids are t0000.. in the sorted order of species names
    alns_sp, family = upham.read_alignments(order)
    taxa = sorted(set().union(*alns_sp.values()))
    assert len(taxa) == len(ids), f"{order}: {len(taxa)} species vs {len(ids)} ids"
    fams = {}
    for i, sp in enumerate(taxa):
        fams.setdefault(family[sp], set()).add(i)
    fams = {f: frozenset(S) for f, S in fams.items() if len(S) >= 2}
    others = {m: f"{d}/{onekp.TREE.get(m, f'm.{m}.tre')}" for m in row["monophyly"]}
    for m, f in found.items():
        row["monophyly"][m] = upham.monophyly(f, ids, fams)
        for o, g in others.items():
            if metrics.ok(f) and metrics.ok(g):
                row["pairwise"][f"{m}|{o}"] = onekp.nrf(f, g, ids)
    json.dump(row, open(f"{HERE}/results/full/upham_{order}.json", "w"), indent=1)
    print(json.dumps({"order": order, "monophyletic": {m: row["monophyly"][m] if row["monophyly"][m] == "FAIL"
                      else row["monophyly"][m]["monophyletic"] for m in found}, "secs": {m: row["secs"][m] for m in found}}),
          flush=True)

def main():
    if MODE == "upham":
        for order in sys.argv[2:]:  # argv[1] is upham.py's data directory
            upham_one(order)
        return
    reps = grid.parse_range(sys.argv[1])
    method = "fasttree" if MODE == "simphy" else "iqtree"
    jobs = [(ils, rep, cond, method) for ils in grid.ILS for rep in reps for cond in sf.CONDS]
    if method == "fasttree":
        with Pool(4) as pool:
            rows = pool.map(simphy_one, jobs)
    else:
        rows = [simphy_one(j) for j in jobs]  # IQ-TREE uses 8 threads itself
    os.makedirs(f"{HERE}/results/full", exist_ok=True)
    json.dump(rows, open(f"{HERE}/results/full/simphy_concat_{method}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
