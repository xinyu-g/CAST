"""CAST then GTM with a study partition taken from the data (2026-11-18), c2, c4, c8.

Each gene's study is known (onekp.presence with labels, same seed as njm.py; the gene sets are checked against
genes.tre). Partition rule: a taxon goes to the only non-backbone study whose genes contain it; a taxon in genes of
several studies (the 2 outgroups of each study, which also sit in their own study) goes to the study whose other
single-study taxa are closest on average in CAST's tree (edge count). The first version used the observed distance
matrix (v2.D.csv) and misassigned every such taxon in two test datasets, since the matrix entries between a study's
outgroup and its ingroup come from that study's genes only. Constraint trees as for the
oracle partition in gtm_baseline.py (ASTRAL-III with the study outgroups, then pruned); guides CAST and ASTRID-SP.
Variant "core" (added after the first run): constraint trees on each study's single-study taxa only; taxa in genes of
several studies enter as single-taxon trees and are placed by CAST's tree.

  python gtm_studies.py [workers]  ->  results/full/gtm_studies.{json,md}
"""
import json, os, random, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import njm, onekp, tree_free as tf
from analyze import boot_ci

R = f"{gb.HERE}/results/full"


def data_partition(d, st, gts_all, taxa, ils, rep, kind, cond):
    c = int(cond[1:])
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts_all]
    labels = {}
    pres, _ = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"), labels)
    written = [frozenset(l.taxon.label for l in t.leaf_node_iter()) for t in gb.gene_trees(f"{d}/genes.tre")]
    kept = [g for g in sorted(pres) if len(pres[g]) >= 4]
    assert [frozenset(pres[g]) for g in kept] == written, d
    studies = sorted({labels[g] for g in kept if labels[g] != "backbone"})
    count = {t: {s: 0 for s in studies} for t in taxa}
    for g in kept:
        if labels[g] != "backbone":
            for t in pres[g]:
                count[t][labels[g]] += 1
    member = {t: [s for s in studies if count[t][s] > 0] for t in taxa}
    ct = gf.utree(gb.existing(d, "njm")["cast"])
    pdm = ct.phylogenetic_distance_matrix()
    node = {l.taxon.label: l.taxon for l in ct.leaf_node_iter()}
    dist = lambda a, b: pdm.path_edge_count(node[a], node[b])
    core = {s: [t for t in taxa if member[t] == [s]] for s in studies}
    assign, how = {}, {"single": 0, "distance": 0, "backbone_only": 0}
    for t in taxa:
        if len(member[t]) == 1:
            assign[t], k = member[t][0], "single"
        else:
            cand = member[t] or studies  # a taxon only in backbone genes: nearest study among all
            def md(s):
                v = [dist(t, u) for u in core[s] if u != t]
                return np.mean(v) if v else np.inf
            assign[t], k = min(cand, key=md), ("distance" if member[t] else "backbone_only")
        how[k] += 1
    parts = [sorted(t for t in taxa if assign[t] == s) for s in studies]
    # "core" variant: only taxa in a single study's genes; the others become single-taxon trees placed by the guide
    cores = [sorted(core[s]) for s in studies if core[s]] + [[t] for t in taxa if len(member[t]) != 1]
    return [S for S in parts if S], how, cores


def job(j):
    ils, rep, kind, cond = j
    d = gf.run_dir(cond, ils, rep, kind)
    st, gts_all, taxa = njm.load(ils, rep, kind)
    oracle = gb.oracle_groups(st, cond, ils, rep, kind)
    parts, how, cores = data_partition(d, st, gts_all, taxa, ils, rep, kind, cond)
    lab = {t: i for i, S in enumerate(oracle) for t in S}
    # recovery: taxa whose inferred part's majority oracle group is not their own
    wrong = 0
    for S in parts:
        maj = max(set(lab[t] for t in S), key=lambda g: sum(lab[t] == g for t in S))
        wrong += sum(lab[t] != maj for t in S)
    exact = sorted(map(tuple, parts)) == sorted(map(tuple, (sorted(S) for S in oracle)))
    gts = gb.gene_trees(f"{d}/genes.tre")
    sd = f"{d}/gtm/studies"
    os.makedirs(sd, exist_ok=True)
    ct, un = [], 0
    for i, S in enumerate(parts):
        ps, n = gb.constraint_tree(gts, S, gb.outgroups(gts, S), f"{sd}/s{i}")
        ct += ps
        un += n
    cct = []
    for i, S in enumerate(cores):
        if len(S) == 1:
            cct.append(f"{sd}/core_single{i}.tre")
            open(cct[-1], "w").write(f"{S[0]};\n")
        else:
            cct += gb.constraint_tree(gts, S, gb.outgroups(gts, S), f"{sd}/core{i}")[0]
    sfile = f"{d}/species.tre"
    guides = gb.existing(d, "njm")
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "how": how, "misassigned": wrong, "exact": exact,
           "unplaced": un, "score": {}}
    for g in ("cast", "astrid_sp"):
        out = gf.gtm(guides[g], ct, f"{sd}/gtm_{g}.tre")
        row["score"][f"gtm_data/{g}"] = gf.score(out, sfile, taxa, oracle) if out else "FAIL"
    out = gf.gtm(guides["cast"], cct, f"{sd}/gtm_core_cast.tre")
    row["score"]["gtm_core/cast"] = gf.score(out, sfile, taxa, oracle) if out else "FAIL"
    for m in ("cast", "astral", "astrid_sp"):
        row["score"][m] = gf.score(guides[m], sfile, taxa, oracle)
    grid = f"{d}/gtm/grid_est_cast.tre"
    row["score"]["gtm_oracle/cast"] = gf.score(grid, sfile, taxa, oracle)
    return row


def main():
    jobs = gf.jobs_njm(["c2", "c4", "c8"])
    with Pool(WORKERS) as pool:
        rows = pool.map(gf.safe(job) if False else _job, jobs, chunksize=1)
    json.dump(rows, open(f"{R}/gtm_studies.json", "w"), indent=1)
    md = ["# CAST then GTM with a study partition from the data (gtm_studies.py)\n",
          "nFN (true splits missed), mean over 40 datasets per condition; differences paired with 95% bootstrap CI.\n",
          "| cond | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | GTM data / CAST guide | GTM oracle / CAST guide | "
          "GTM data / ASTRID-SP | GTM data/CAST − CAST | GTM data/CAST − ASTRAL-III | resolved | GTM core/CAST − CAST | core resolved |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    bad = [r for r in rows if "error" in r]
    rows = [r for r in rows if "error" not in r]
    for c in ("c2", "c4", "c8"):
        rs = [r for r in rows if r["cond"] == c]
        v = lambda m, k="nFN": [r["score"][m][k] for r in rs]
        dif = lambda a, b: (lambda x: f"{np.mean(x):+.3f} [{boot_ci(x)[0]:+.3f}, {boot_ci(x)[1]:+.3f}] "
                            f"{sum(y < 0 for y in x)}/{sum(y == 0 for y in x)}/{sum(y > 0 for y in x)}")(
            [p - q for p, q in zip(v(a), v(b))])
        md.append(f"| {c} | {sum(r['exact'] for r in rs)}/{len(rs)} | {np.mean([r['misassigned'] for r in rs]):.2f} | "
                  f"{np.mean(v('cast')):.3f} | {np.mean(v('astral')):.3f} | {np.mean(v('gtm_data/cast')):.3f} | "
                  f"{np.mean(v('gtm_oracle/cast')):.3f} | {np.mean(v('gtm_data/astrid_sp')):.3f} | "
                  f"{dif('gtm_data/cast', 'cast')} | {dif('gtm_data/cast', 'astral')} | "
                  f"{np.mean(v('gtm_data/cast', 'resolved')):.3f} | {dif('gtm_core/cast', 'cast')} | "
                  f"{np.mean(v('gtm_core/cast', 'resolved')):.3f} |")
    md.append("")
    md.append("Assignment: " + ", ".join(f"{k} {sum(r['how'][k] for r in rows)}" for k in rows[0]["how"]) +
              f" taxa; unplaced by ASTRAL {sum(r['unplaced'] for r in rows)}; failed jobs {len(bad)}.")
    md.append("nRF, GTM data / CAST guide − CAST: " + ", ".join(
        f"{c} {np.mean([r['score']['gtm_data/cast']['nRF'] - r['score']['cast']['nRF'] for r in rows if r['cond'] == c]):+.3f}"
        for c in ("c2", "c4", "c8")))
    open(f"{R}/gtm_studies.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


def _job(j):
    try:
        return job(j)
    except Exception as e:
        import traceback
        print(json.dumps({"job": j, "error": repr(e), "tb": traceback.format_exc()[-600:]}), flush=True)
        return {"job": j, "error": repr(e)}


if __name__ == "__main__":
    main()
