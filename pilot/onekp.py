"""Feasibility check on the 1KP pilot data (Wickett et al. 2014): 852 FNA2AA gene trees on 103 taxa.

The published gene trees are pruned under the study-combination model (c clade studies plus a backbone
of two taxa per group that gets 20% of the loci, 10% dropout) and, at c = 2 only, under a uniform control
with the same number of taxon pairs summed over gene trees. Each method's tree is scored against the tree
the same method estimates from all genes and taxa ("self", nRF and nQD), and against the published ASTRAL
tree ("nRF") and the branches it shares with the published concatenation tree ("FN_shared"). For H1a, the
study-combination matrices are also masked further (see masked_runs).

  python onekp.py <download dir> [reps]
"""
import itertools, json, os, random, re, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import dendropy
from dendropy.calculate import treecompare
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid, pilot, metrics, corrected as co

HERE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.realpath(sys.argv[1])
REPS = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 10
OUT = f"{HERE}/data/full/onekp"
MASK_FRACS = (0.25, 0.5)  # H1a: fractions of the observed between-group entries that are masked
REF = f"{DL}/sp/trees/astral.FNA2AA.untrimmed.allPos.final.tre"
CONCAT = f"{DL}/sp/trees/FNA2AA.untrimmed.allPos.unpartitioned.final.tre"
CHLOROPHYTES = ["Pyramimonas_parkeae", "Nephroselmis_pyriformis", "Monomastix_opisthostigma", "Uronema_sp"]
BACKBONE_FRAC = 0.2
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"

def read(path_or_str, tns, is_path=True):
    kw = {"path": path_or_str} if is_path else {"data": path_or_str}
    return dendropy.Tree.get(schema="newick", taxon_namespace=tns, rooting="force-unrooted",
                             preserve_underscores=True, **kw)

def clean(tree):
    return tree.as_string(schema="newick", suppress_edge_lengths=True, suppress_internal_node_labels=True,
                          suppress_rooting=True).strip()

def load():
    """Gene trees and reference trees with taxa renamed to t000..t102 (the pilot helpers drop underscores)."""
    genes = open(f"{DL}/gl/astral-genelist/FNA2AA-C123-untrim-allgenes.txt").read().split()
    raw = [open(f"{DL}/gt/FNA2AA/raxmlboot.{g}/RAxML_bipartitions.final").read().strip() for g in genes]
    names = sorted(set(re.findall(r"[(,]([^():,;\[\]]+)", open(REF).read())))
    rename = {t: f"t{i:03d}" for i, t in enumerate(names)}
    tns = dendropy.TaxonNamespace()
    gts = []
    for s in raw:
        t = read(s, tns, False)
        for leaf in t.leaf_node_iter():
            leaf.taxon = tns.require_taxon(rename[leaf.taxon.label])
        gts.append(t)
    refs = {}
    for k, f in (("ref", REF), ("concat", CONCAT)):
        t = read(f, tns)
        for leaf in t.leaf_node_iter():
            leaf.taxon = tns.require_taxon(rename[leaf.taxon.label])
        refs[k] = t
    return gts, refs, [rename[t] for t in names], rename

def rooted_reference(ref, rename):
    s = ref.as_string(schema="newick", suppress_internal_node_labels=True, suppress_rooting=True)
    t = dendropy.Tree.get(data=s, schema="newick", rooting="force-rooted")
    out = [rename[x] for x in CHLOROPHYTES]
    mrca = t.mrca(taxon_labels=out)
    t.reroot_at_edge(mrca.edge, update_bipartitions=False)
    return t

class TooFewGroups(Exception):
    """The species tree cannot be cut into c groups of at least MIN_CLADE taxa; the replicate is excluded."""

def presence(stree, gene_taxa, c, rng, labels=None):
    """Study-combination model on top of the taxa already present in each published gene tree. If labels is a
    dict, it receives each gene's study ("backbone" or "study<k>"); this does not change the random draws."""
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    sets = [sorted(S) for S in grid.cut_groups(stree, c)]
    if len(sets) < c:
        raise TooFewGroups(f"only {len(sets)} groups for c={c}")
    pdm = stree.phylogenetic_distance_matrix()
    lab = {t.label: t for t in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):
        others = [(pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i]
        out = set(rng.sample(sets[min(others)[1]], 2)) if others else set()
        studies.append(set(S) | out)
    backbone = set()
    for S in sets:
        backbone |= set(rng.sample(S, 2))
    order = list(range(len(gene_taxa)))
    rng.shuffle(order)
    nb = round(BACKBONE_FRAC * len(order))
    pres = {}
    for k, g in enumerate(order):
        study = backbone if k < nb else studies[(k - nb) % len(studies)]
        if labels is not None:
            labels[g] = "backbone" if k < nb else f"study{(k - nb) % len(studies)}"
        pres[g] = {t for t in sorted(study & gene_taxa[g]) if rng.random() >= pilot.DROPOUT}
    return pres, [len(S) for S in sets]

def pairs(pres):
    return sum(len(s) * (len(s) - 1) // 2 for s in pres.values() if len(s) >= 4)

def complete(pres):
    """True when every pair of taxa occurs together in some gene that is kept (at least 4 taxa)."""
    taxa = sorted(set().union(*pres.values()))
    seen = {t: set() for t in taxa}
    for s in pres.values():
        if len(s) >= 4:
            for t in s:
                seen[t] |= s
    return all(len(seen[t]) == len(taxa) for t in taxa)

def uniform(gene_taxa, target_pairs, rng, max_draws=100):
    """Uniform deletion with the rate chosen so the expected number of taxon pairs matches target_pairs.
    Deletions are redrawn until the matrix is complete; raises RuntimeError after max_draws attempts."""
    p = (target_pairs / sum(len(s) * (len(s) - 1) / 2 for s in gene_taxa)) ** 0.5
    for draw in range(max_draws):
        pres = {g: {t for t in sorted(s) if rng.random() < p} for g, s in enumerate(gene_taxa)}
        if complete(pres):
            return pres
    raise RuntimeError(f"uniform control incomplete after {max_draws} draws")

def write_genes(gts, pres, path):
    lines = []
    for g, keep in sorted(pres.items()):
        if len(keep) < 4:
            continue
        t = gts[g].clone(depth=1)
        t.retain_taxa_with_labels(keep)
        lines.append(clean(t))
    open(path, "w").write("\n".join(lines) + "\n")
    return len(lines)

def matrix(gene_file, taxa, counterfactual_from=None):
    """Average internode distances. With counterfactual_from (full gene trees, aligned with the lines of
    gene_file), distances come from the unpruned trees but only for pairs present in the pruned tree."""
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa); S = np.zeros((n, n)); N = np.zeros((n, n))
    for k, line in enumerate(open(gene_file)):
        pruned = dendropy.Tree.get(data=line, schema="newick", rooting="force-unrooted", preserve_underscores=True)
        src = pruned if counterfactual_from is None else counterfactual_from[k]
        # A degree-2 root (rooted Newick, or a pruned trifurcation) is not a node of the unrooted tree that
        # ASTRID's internode distance is defined on. Until 2026-11-08 it was counted, adding 1 to every pair
        # across it; results written before then used that matrix.
        src.collapse_basal_bifurcation()
        for e in src.postorder_edge_iter(): e.length = 1.0
        pdm = src.phylogenetic_distance_matrix()
        lab = {x.taxon.label: x.taxon for x in src.leaf_node_iter()}
        present = [x.taxon.label for x in pruned.leaf_node_iter()]
        for a, b in itertools.combinations(present, 2):
            d = pdm.distance(lab[a], lab[b]) - 1
            i, j = idx[a], idx[b]
            S[i, j] += d; S[j, i] += d; N[i, j] += 1; N[j, i] += 1
    D = np.where(N > 0, S / np.maximum(N, 1), np.nan)
    np.fill_diagonal(D, 0.0)
    return D, N

def masks(D, groups, taxa, rng):
    """H1a masks of the observed entries: for each fraction f in MASK_FRACS, "between" masks f of the observed
    between-group entries, and "uniform" masks the same number drawn from all observed entries. Masks are
    nested (the 50% mask contains the 25% mask). Returns {name: list of (i, j) with i < j}."""
    g = {t: k for k, grp in enumerate(groups) for t in grp}
    obs = [(i, j) for i, j in zip(*np.triu_indices(len(taxa), 1)) if not np.isnan(D[i, j])]
    between = [(i, j) for i, j in obs if g[taxa[i]] != g[taxa[j]]]
    rng.shuffle(between); rng.shuffle(obs)
    out = {}
    for f in MASK_FRACS:
        k = round(f * len(between))
        out[f"between{round(100 * f)}"] = between[:k]
        out[f"uniform{round(100 * f)}"] = obs[:k]
    return out

def masked_runs(D, N, groups, taxa, pre, rng):
    """Matrix-based methods (NJ*, BioNJ*, MVR*, calibrated ASTRID-2 in Python) on each H1a mask. The Python
    pipeline also runs on the unmasked matrix as m.calpy in run_methods, so before/after use the same method."""
    out = {}
    for name, cells in masks(D, groups, taxa, rng).items():
        Dm, Nm = D.copy(), N.copy()
        for i, j in cells:
            Dm[i, j] = Dm[j, i] = np.nan; Nm[i, j] = Nm[j, i] = 0
        off = ~np.eye(len(taxa), dtype=bool)
        trees = pilot.distance_methods(Dm, Nm, taxa, f"{pre}.{name}")
        trees["calpy"] = co.astrid_py(Dm, taxa, f"{pre}.{name}.calpy")
        out[name] = {"masked": len(cells), "missing_frac": round(float(np.isnan(Dm[off]).mean()), 3), "trees": trees}
    return out

def score(refs, est, taxa):
    if not est or not os.path.exists(est) or os.path.getsize(est) == 0:
        return "FAIL"
    tns = dendropy.TaxonNamespace(taxa)
    r = read(clean(refs["ref"]), tns, False); c = read(clean(refs["concat"]), tns, False)
    e = read(est, tns)
    for t in (r, c, e): t.encode_bipartitions()
    rb = {b for b in r.bipartition_encoding if not b.is_trivial()}
    cb = {b for b in c.bipartition_encoding if not b.is_trivial()}
    eb = {b for b in e.bipartition_encoding if not b.is_trivial()}
    shared = rb & cb
    return {"nRF": round((len(rb - eb) + len(eb - rb)) / (2 * (len(taxa) - 3)), 3),
            "FN_shared": round(len(shared - eb) / len(shared), 3)}

def run_methods(gene_file, D, N, taxa, pre, astral=True):
    """Every method's tree file (None on failure) and running time in seconds. ASTRID-2 times include about a
    second of Docker start-up; twostage excludes the calibrated fill-in that produces its starting tree."""
    trees, secs = {}, {}
    trees.update(pilot.distance_methods(D, N, taxa, pre))
    for m in trees:  # distance_methods appends each method's R time to pilot.TIMES
        if trees[m]:
            secs[m] = round(pilot.TIMES[f"ape_{m}"][-1], 2)
    for name, binary in grid.ASTRID2.items():
        ok = grid.run_astrid2(binary, gene_file, f"{pre}.{name}.tre")
        trees[name] = f"{pre}.{name}.tre" if ok is not None else None
        secs[name] = ok and round(ok, 2)
    ok = grid.run_astrid2(grid.ASTRID2_CALIB[0], gene_file, f"{pre}.astrid2cal.tre", grid.ASTRID2_CALIB[1])
    trees["astrid2cal"] = f"{pre}.astrid2cal.tre" if ok is not None else None
    secs["astrid2cal"] = ok and round(ok, 2)
    t = time.time()
    trees["calpy"] = co.astrid_py(D, taxa, f"{pre}.calpy")
    secs["calpy"] = round(time.time() - t, 2)
    if trees["astrid2p"]:
        t = time.time()
        built = co.build_trees(D, co.internode(trees["astrid2p"], taxa), taxa, f"{pre}.calfill")
        trees["calfill"] = built["fillfme"]
        secs["calfill"] = round(time.time() - t, 2)
    if astral:
        t = time.time()
        trees["astral"] = pilot.run_astral(gene_file, pre)
        secs["astral"] = round(time.time() - t, 2)
    t = time.time()
    subprocess.run([ASTEROID, "-i", gene_file, "-p", f"{pre}.asteroid", "-r", "10"], capture_output=True)
    trees["asteroid"] = f"{pre}.asteroid.bestTree.newick"
    secs["asteroid"] = round(time.time() - t, 2)
    if trees.get("calfill"):
        t = time.time()
        subprocess.run([ASTEROID, "-i", gene_file, "-p", f"{pre}.twostage", "-t", trees["calfill"]], capture_output=True)
        trees["twostage"] = f"{pre}.twostage.bestTree.newick"
        secs["twostage"] = round(time.time() - t, 2)
    return trees, secs

def counterfactual(gf, gts, pres, N, taxa, d, astrid2p):
    """H1b counterfactual: same missing entries, distances from unpruned trees. Besides NJ*, BioNJ* and MVR*,
    calibrated fill-in is run on it with the starting tree from the pruned data so that it always returns a tree."""
    full = [gts[g] for g, keep in sorted(pres.items()) if len(keep) >= 4]
    Dc, _ = matrix(gf, taxa, counterfactual_from=full)
    cf = pilot.distance_methods(Dc, N, taxa, f"{d}/cf")
    if metrics.ok(astrid2p):
        cf["calfill"] = co.build_trees(Dc, co.internode(astrid2p, taxa), taxa, f"{d}/cf.calfill")["fillfme"]
    return cf

def run_one(job):
    cond, rep = job
    gts, refs, taxa, rename = load()
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    stree = rooted_reference(refs["ref"], rename)
    d = f"{OUT}/{cond}_{rep}"; os.makedirs(d, exist_ok=True)
    rng = random.Random(f"onekp-{cond}-{rep}")
    if cond == "full":
        pres, sizes = {g: s for g, s in enumerate(gene_taxa)}, None
    elif cond.startswith("c"):
        pres, sizes = presence(stree, gene_taxa, int(cond[1:]), rng)
        groups = grid.cut_groups(stree, int(cond[1:]))  # the same groups presence() used
    else:  # uniform control matched to the c condition named after "u"
        ref_pres, _ = presence(stree, gene_taxa, int(cond[1:]), random.Random(f"onekp-c{cond[1:]}-{rep}"))
        pres, sizes = uniform(gene_taxa, pairs(ref_pres), rng), None
    gf = f"{d}/genes.tre"
    ngenes = write_genes(gts, pres, gf)
    D, N = matrix(gf, taxa)
    off = ~np.eye(len(taxa), dtype=bool)
    row = {"cond": cond, "rep": rep, "groups": sizes, "genes_used": ngenes,
           "cells_kept": sum(len(s) for s in pres.values()), "pairs": pairs(pres),
           "missing_entries": int(np.isnan(D[off]).sum() // 2),
           "missing_frac": round(float(np.isnan(D[off]).mean()), 3)}
    trees, secs = run_methods(gf, D, N, taxa, f"{d}/m")
    row["score"] = {m: score(refs, f, taxa) for m, f in trees.items()}
    row["secs"] = secs
    if cond.startswith("c"):
        cf = counterfactual(gf, gts, pres, N, taxa, d, trees.get("astrid2p"))
        row["score_counterfactual"] = {m: score(refs, f, taxa) for m, f in cf.items()}
        row["masked"] = masked_runs(D, N, groups, taxa, f"{d}/mask", random.Random(f"onekp-{cond}-{rep}-mask"))
        for v in row["masked"].values():
            v["score"] = {m: score(refs, f, taxa) for m, f in v.pop("trees").items()}
    json.dump(row, open(f"{d}/row.json", "w"), indent=1)
    print(json.dumps({k: row[k] for k in ("cond", "rep", "groups", "genes_used", "missing_entries", "missing_frac")} |
                     {"nRF": {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}}), flush=True)
    return row

TREE = {"calfill": "m.calfill.fillfme.tre", "asteroid": "m.asteroid.bestTree.newick",
        "twostage": "m.twostage.bestTree.newick", "calpy": "m.calpy.spr.tre"}

def nrf(a, b, taxa):
    if not all(f and os.path.exists(f) and os.path.getsize(f) > 0 for f in (a, b)):
        return "FAIL"
    tns = dendropy.TaxonNamespace(taxa)
    x, y = read(a, tns), read(b, tns)
    x.encode_bipartitions(); y.encode_bipartitions()
    return round(treecompare.symmetric_difference(x, y) / (2 * (len(taxa) - 3)), 3)

def self_scores(row, taxa):
    """nRF and nQD between each method's tree and the same method's tree on the full data."""
    d, full = f"{OUT}/{row['cond']}_{row['rep']}", f"{OUT}/full_1"
    path = lambda base, m, pre="m": f"{base}/{TREE.get(m, f'm.{m}.tre')}".replace("/m.", f"/{pre}.", 1)
    vs_full = lambda f, m: metrics.score(f, path(full, m), taxa) if metrics.ok(path(full, m)) else "FAIL"
    row["self"] = {m: vs_full(path(d, m), m) for m in row["score"]}
    if "score_counterfactual" in row:
        row["self_counterfactual"] = {m: vs_full(path(d, m, "cf"), m) for m in row["score_counterfactual"]}
    for name, v in row.get("masked", {}).items():
        v["self"] = {m: vs_full(path(d, m, f"mask.{name}"), m) for m in v["score"]}
    return row

def main():
    jobs = [("full", 1)] + [(f"c{c}", r) for c in (2, 4, 8) for r in range(1, REPS + 1)] + \
           [("u2", r) for r in range(1, REPS + 1)]
    todo = [j for j in jobs if not os.path.exists(f"{OUT}/{j[0]}_{j[1]}/row.json")]
    with Pool(4) as pool:
        pool.map(run_one, todo)
    rows = [json.load(open(f"{OUT}/{c}_{r}/row.json")) for c, r in jobs]
    taxa = load()[2]
    rows = [self_scores(r, taxa) for r in rows]
    os.makedirs(f"{HERE}/results/full", exist_ok=True)
    json.dump(rows, open(f"{HERE}/results/full/onekp.json", "w"), indent=1)

if __name__ == "__main__":
    main()
