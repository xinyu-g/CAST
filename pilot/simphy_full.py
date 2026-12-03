"""SimPhy grid (100 taxa, 200 genes x 500 sites; moderate and high ILS) with the full pipeline of njm.py.

Conditions: unpruned ("full"); study combination for c in {2,4,8} x backbone b in {0, 0.3, 0.6}; locus sharing
o in {0.02, 0.05, 0.1} for c in {4,8} with b = 0; and four controls that leave the matrix complete: uniform 40%
deletion ("uniform40"), the clade model of Nute et al. 2018 ("nute55", "nute95"), heterogeneous deletion after
Morel et al. 2023 ("morel40") and uniform deletion matched on taxon pairs to c2_b0 ("u2").

The pilot conditions reuse the pilot's gene trees (data/<ils>_<rep>/<cond>/{true,est}.tre); their presence is
regenerated from the same seeds and checked against the taxa of those trees. "full", "u2" and "morel40" are
built here with pilot.gene_trees (FastTree for "est"). Scoring, counterfactuals and masks follow njm.py; edge
types use the groups of the condition's c, and c = 2 for the controls.

  python simphy_full.py <reps, e.g. 4-13> [gt kinds, comma-separated]
"""
import json, os, random, re, sys
from multiprocessing import Pool
import numpy as np
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, metrics, onekp, pilot, corrected as co  # onekp's module-level argv parsing is harmless here

HERE = os.path.dirname(os.path.abspath(__file__))
REPS = grid.parse_range(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1][:1].isdigit() else list(range(4, 14))
KINDS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["est", "true"]
OUT = f"{HERE}/data/full/simphy"
RESULTS = f"{HERE}/results/full/simphy.json"
PILOT_CONDS = [(c, b) for c in (2, 4, 8) for b in (0, 0.3, 0.6)] + grid.OVERLAP_CONDS + ["uniform40"] + grid.NUTE_CONDS
CONDS = ["full"] + [grid.cname(c) for c in PILOT_CONDS] + ["morel40", "u2"]
MOREL_MU, MOREL_NU = 0.225, 5  # 1 - (1 - mu)^2 = 0.40 missing cells on average, as in uniform40

def species(ils, rep):
    return dendropy.Tree.get(data=pilot.strip_species(open(grid.species_tree_file(ils, rep)).read()), schema="newick")

def morel(taxa, rng, max_draws=100):
    """Morel et al. 2023: species a and gene k get deletion probabilities d_s(a), d_f(k) ~ Beta with mean mu and
    alpha + beta = nu; a is deleted from k by the species step with d_s(a), then by the gene step with d_f(k).
    Redrawn until every pair of taxa shares a kept gene, so the matrix is complete."""
    a, b = MOREL_MU * MOREL_NU, (1 - MOREL_MU) * MOREL_NU
    for draw in range(max_draws):
        ds = {t: rng.betavariate(a, b) for t in taxa}
        df = [rng.betavariate(a, b) for _ in range(pilot.NGENES)]
        pres = {g: {t for t in taxa if rng.random() >= ds[t] and rng.random() >= df[g]} for g in range(pilot.NGENES)}
        if onekp.complete(pres):
            return pres
    raise RuntimeError("no complete Morel draw")

def presence(ils, rep, cond, stree, taxa):
    if cond == "full":
        return {g: set(taxa) for g in range(pilot.NGENES)}
    if cond == "morel40":
        return morel(taxa, random.Random(f"{ils}-{rep}-morel40"))
    if cond == "u2":
        ref = presence(ils, rep, "c2_b0", stree, taxa)
        return onekp.uniform([set(taxa)] * pilot.NGENES, onekp.pairs(ref), random.Random(f"{ils}-{rep}-u2"))
    spec = next(c for c in PILOT_CONDS if grid.cname(c) == cond)
    out = grid.presence(stree, taxa, spec, random.Random(f"{ils}-{rep}-{cond}"))  # the pilot's seed
    return out[0] if isinstance(out, tuple) else out

def prepare(ils, rep):
    """Presence and gene trees for every condition of one replicate (FastTree runs in a pool, so not in a worker)."""
    key = grid.simulate_alignments(ils, rep)
    stree = species(ils, rep)
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    os.makedirs(f"{OUT}/presence", exist_ok=True)
    for cond in CONDS:
        pf = f"{OUT}/presence/{ils}_{rep}_{cond}.json"
        if os.path.exists(pf):
            continue
        pres = presence(ils, rep, cond, stree, taxa)
        ddir = f"{HERE}/data/{key}/{cond}"
        if not all(os.path.exists(f"{ddir}/{k}.tre") for k in ("true", "est")):
            pilot.gene_trees(key, cond, pres)
            for f in os.listdir(ddir):
                if re.match(r"g\d+\.(fa|ft\.tre)$", f):
                    os.remove(f"{ddir}/{f}")
        kept = [sorted(s) for g, s in sorted(pres.items()) if len(s) >= 4]
        for kind in ("true", "est"):
            lines = [l for l in open(f"{ddir}/{kind}.tre") if l.strip()]
            got = [sorted(x.taxon.label for x in dendropy.Tree.get(data=l, schema="newick").leaf_node_iter()) for l in lines]
            assert got == kept, f"{ils}_{rep} {cond} {kind}: gene trees do not match the regenerated presence"
        json.dump({str(g): sorted(s) for g, s in pres.items()}, open(pf, "w"))

def run_one(job):
    ils, rep, kind, cond = job
    d = f"{OUT}/{ils}_{rep}_{kind}_{cond}"
    if os.path.exists(f"{d}/row.json"):
        return json.load(open(f"{d}/row.json"))
    os.makedirs(d, exist_ok=True)
    key = f"{ils}_{rep}"
    stree = species(ils, rep)
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    sfile = f"{d}/species.tre"
    open(sfile, "w").write(onekp.clean(stree) + "\n")
    pres = {int(g): set(s) for g, s in json.load(open(f"{OUT}/presence/{ils}_{rep}_{cond}.json")).items()}
    gf = f"{d}/genes.tre"
    open(gf, "w").write(open(f"{HERE}/data/{key}/{cond}/{kind}.tre").read())
    c = int(cond[1]) if cond.startswith("c") else 2
    groups = grid.cut_groups(stree, c)
    D, N = onekp.matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    m = re.match(r"c(\d)_b([\d.]+)(?:_o([\d.]+))?$", cond)
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond,
           "c": int(m[1]) if m else None, "b": float(m[2]) if m else None, "o": float(m[3]) if m and m[3] else 0.0 if m else None,
           "groups": [len(g) for g in groups], "genes_used": sum(len(s) >= 4 for s in pres.values()),
           "pairs": onekp.pairs(pres), "missing_frac": round(float(np.isnan(D[off]).mean()), 3)}
    score = lambda f: metrics.score(f, sfile, taxa, groups)
    trees, row["secs"] = onekp.run_methods(gf, D, N, taxa, f"{d}/m")
    row["score"] = {k: score(f) for k, f in trees.items()}
    if cond.startswith("c"):
        tns = dendropy.TaxonNamespace()
        full = [l for l in open(f"{HERE}/data/{key}/full/{kind}.tre") if l.strip()]
        full = [dendropy.Tree.get(data=full[g], schema="newick", rooting="force-unrooted", taxon_namespace=tns)
                for g, keep in sorted(pres.items()) if len(keep) >= 4]
        Dc, _ = onekp.matrix(gf, taxa, counterfactual_from=full)
        cf = pilot.distance_methods(Dc, N, taxa, f"{d}/cf")
        if metrics.ok(trees.get("astrid2p")):
            cf["calfill"] = co.build_trees(Dc, co.internode(trees["astrid2p"], taxa), taxa, f"{d}/cf.calfill")["fillfme"]
        row["score_counterfactual"] = {k: score(f) for k, f in cf.items()}
        row["masked"] = onekp.masked_runs(D, N, groups, taxa, f"{d}/mask", random.Random(f"simphy-{ils}-{rep}-{kind}-{cond}-mask"))
        for v in row["masked"].values():
            v["score"] = {k: score(f) for k, f in v.pop("trees").items()}
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    nrf = lambda sc: {k: (v if v == "FAIL" else v["nRF"]) for k, v in sc.items()}
    print(json.dumps({k: row[k] for k in ("ils", "rep", "gt", "cond", "missing_frac")} | {"nRF": nrf(row["score"])}), flush=True)
    return row

def main():
    for ils in grid.ILS:
        for rep in REPS:
            prepare(ils, rep)
            print(f"prepared {ils}_{rep}", flush=True)
    jobs = [(ils, rep, kind, cond) for ils in grid.ILS for rep in REPS for kind in KINDS for cond in CONDS]
    with Pool(4) as pool:
        rows = pool.map(run_one, jobs)
    os.makedirs(os.path.dirname(RESULTS), exist_ok=True)
    json.dump(rows, open(RESULTS, "w"), indent=1)

if __name__ == "__main__":
    main()
