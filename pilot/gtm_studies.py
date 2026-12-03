"""CAST then GTM with a study partition taken from the data (2026-11-18).

Modes (python gtm_studies.py [workers] [mode]):
  c   study combination c2, c4, c8 (data/full/njm)            ->  results/full/gtm_studies.{json,md}
  r   random-studies control r2, r4, r8 (data/full/njm_rand)  ->  results/full/gtm_studies_rand.{json,md}
  ov  overlapping studies (data/full/njm_ov, written here)     ->  results/full/gtm_studies_overlap.{json,md}
  ovn overlapping studies, extra taxa from the nearest other groups (data/full/njm_ovn)
                                                               ->  results/full/gtm_studies_overlap_near.{json,md}

Each gene's study is known (onekp.presence / njm_random_studies.random_presence with labels, same seeds as the runs
that wrote the data; the gene sets are checked against genes.tre). Partition rule: a taxon goes to the only
non-backbone study whose genes contain it; a taxon in genes of several studies goes to the study whose single-study
taxa are closest on average in CAST's tree (edge count). The first version used the observed distance matrix and
misassigned every such taxon in two test datasets. Constraint trees as for the oracle partition in gtm_baseline.py
(ASTRAL-III with the study outgroups, then pruned). Variant "core": constraint trees on each study's single-study
taxa only; taxa in genes of several studies enter as single-taxon trees and are placed by CAST's tree.

Overlapping studies (mode ov): onekp.presence with seed njm-{ils}-{rep}-{kind}-c{c}, except that each study also
contains round(f * |group|) taxa drawn uniformly from the taxa outside the study (separate generator, seed
njm-ov-{ils}-{rep}-{kind}-c{c}-f{f}). With f = 0 the gene sets equal those of data/full/njm. Conditions c4, c8 with
f = 0.05, 0.1, 0.2; CAST (cast.py, two starts), ASTRID-SP (its SP start) and ASTRAL-III are run on the new data.
Mode ovn (2026-11-19) differs only in where the extra taxa come from: the nearest other group (the one that also gives
the study's outgroups, chosen as in onekp.presence), then the next nearest if that group runs out; seed
njm-ovn-{ils}-{rep}-{kind}-c{c}-f{f}.
"""
import json, os, random, subprocess, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
MODE = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1].isdigit() else "c"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import grid, njm, onekp, pilot
import njm_random_studies as nrs
from analyze import boot_ci

HERE = gb.HERE
R = f"{HERE}/results/full"
OV = f"{HERE}/data/full/njm_ov"
OVN = f"{HERE}/data/full/njm_ovn"
F_OV = (0.05, 0.1, 0.2)
OUTS = {"c": "gtm_studies", "r": "gtm_studies_rand", "ov": "gtm_studies_overlap", "ovn": "gtm_studies_overlap_near"}


def overlap_presence(stree, gene_taxa, c, f, rng, rng_extra, labels, near=False):
    """onekp.presence plus round(f * |group|) extra taxa per study, drawn uniformly from outside the study, or with
    near=True from the nearest other groups in turn."""
    taxa = sorted(l.taxon.label for l in stree.leaf_node_iter())
    sets = [sorted(S) for S in grid.cut_groups(stree, c)]
    pdm = stree.phylogenetic_distance_matrix()
    lab = {t.label: t for t in stree.taxon_namespace}
    studies = []
    for i, S in enumerate(sets):
        others = [(pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i]
        out = set(rng.sample(sets[min(others)[1]], 2)) if others else set()
        studies.append(set(S) | out)
    for i, S in enumerate(sets):
        k = round(f * len(S))
        if k and not near:
            studies[i] |= set(rng_extra.sample(sorted(set(taxa) - studies[i]), k))
        elif k:
            for _, j in sorted((pdm(lab[S[0]], lab[O[0]]), j) for j, O in enumerate(sets) if j != i):
                pool = sorted(set(sets[j]) - studies[i])
                take = rng_extra.sample(pool, min(k, len(pool)))
                studies[i] |= set(take)
                k -= len(take)
                if not k:
                    break
    backbone = set()
    for S in sets:
        backbone |= set(rng.sample(S, 2))
    order = list(range(len(gene_taxa)))
    rng.shuffle(order)
    nb = round(onekp.BACKBONE_FRAC * len(order))
    pres = {}
    for k, g in enumerate(order):
        study = backbone if k < nb else studies[(k - nb) % len(studies)]
        labels[g] = "backbone" if k < nb else f"study{(k - nb) % len(studies)}"
        pres[g] = {t for t in sorted(study & gene_taxa[g]) if rng.random() >= pilot.DROPOUT}
    return pres


def presence(mode, st, gene_taxa, ils, rep, kind, c, f=None):
    labels = {}
    if mode == "c":
        pres, _ = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"), labels)
    elif mode == "r":
        pres, _ = nrs.random_presence(st, gene_taxa, c, random.Random(f"njm-rand-{ils}-{rep}-{kind}-r{c}"), labels)
    else:
        tag = "ov" if mode == "ov" else "ovn"
        pres = overlap_presence(st, gene_taxa, c, f, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"),
                                random.Random(f"njm-{tag}-{ils}-{rep}-{kind}-c{c}-f{f}"), labels, near=mode == "ovn")
    return pres, labels


def data_partition(d, pres, labels, taxa, cast):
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
    ct = gf.utree(cast)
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


def ov_dir(ils, rep, kind, c, f, mode="ov"):
    return f"{OV if mode == 'ov' else OVN}/{ils}_{rep}_{kind}_c{c}_f{f}"


def data_dir(mode, ils, rep, kind, cond, f):
    if mode in ("ov", "ovn"):
        return ov_dir(ils, rep, kind, int(cond[1:]), f, mode)
    return gf.run_dir(cond, ils, rep, kind)


def build_ov(d, st, gts_all, pres):
    """Write species.tre and genes.tre, then run CAST and ASTRAL-III; return the tree paths."""
    os.makedirs(d, exist_ok=True)
    sfile, gfile = f"{d}/species.tre", f"{d}/genes.tre"
    if not os.path.exists(f"{d}/m.cast.tre"):
        open(sfile, "w").write(onekp.clean(st) + "\n")
        onekp.write_genes(gts_all, pres, gfile)
        subprocess.run([sys.executable, f"{HERE}/cast.py", gfile, f"{d}/m"], check=True, capture_output=True)
    if not os.path.exists(f"{d}/m.astral.tre") or os.path.getsize(f"{d}/m.astral.tre") == 0:
        subprocess.run(f"{pilot.ASTRAL3} -i {gfile} -o {d}/m.astral.tre 2> {d}/m.astral.log", shell=True)
    return {"cast": f"{d}/m.cast.tre", "astrid_sp": f"{d}/m.sp.tre", "astral": f"{d}/m.astral.tre"}


def job(j):
    mode, ils, rep, kind, cond, f = j
    c = int(cond[1:])
    st, gts_all, taxa = njm.load(ils, rep, kind)
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts_all]
    pres, labels = presence(mode, st, gene_taxa, ils, rep, kind, c, f)
    if mode in ("ov", "ovn"):
        d = ov_dir(ils, rep, kind, c, f, mode)
        guides = build_ov(d, st, gts_all, pres)
    else:
        d = gf.run_dir(cond, ils, rep, kind)
        guides = gb.existing(d, "njm" if mode == "c" else "njm_rand")
    oracle = gb.oracle_groups(st, cond, ils, rep, kind)
    parts, how, cores = data_partition(d, pres, labels, taxa, guides["cast"])
    lab = {t: i for i, S in enumerate(oracle) for t in S}
    wrong = 0  # taxa whose inferred part's majority oracle group is not their own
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
    row = {"mode": mode, "ils": ils, "rep": rep, "gt": kind, "cond": cond, "f": f, "how": how, "misassigned": wrong,
           "exact": exact, "unplaced": un, "shared": sum(len(S) == 1 for S in cores), "score": {}}
    for g in ("cast", "astrid_sp"):
        out = gf.gtm(guides[g], ct, f"{sd}/gtm_{g}.tre")
        row["score"][f"gtm_data/{g}"] = gf.score(out, sfile, taxa, oracle) if out else "FAIL"
    out = gf.gtm(guides["cast"], cct, f"{sd}/gtm_core_cast.tre")
    row["score"]["gtm_core/cast"] = gf.score(out, sfile, taxa, oracle) if out else "FAIL"
    for m in ("cast", "astral", "astrid_sp"):
        row["score"][m] = gf.score(guides[m], sfile, taxa, oracle)
    grid_f = f"{d}/gtm/grid_est_cast.tre"
    if mode != "c" or not os.path.exists(grid_f):  # oracle groups with CAST guide (on random studies: wrong groups)
        oc = []
        for i, S in enumerate(oracle):
            oc += gb.constraint_tree(gts, S, gb.outgroups(gts, S), f"{sd}/oracle{i}")[0]
        grid_f = gf.gtm(guides["cast"], oc, f"{sd}/gtm_oracle_cast.tre")
    row["score"]["gtm_oracle/cast"] = gf.score(grid_f, sfile, taxa, oracle) if grid_f else "FAIL"
    print(json.dumps({"run": os.path.basename(d), "nFN": {k: (v if v == "FAIL" else v["nFN"])
                                                          for k, v in row["score"].items()}}), flush=True)
    return row


def jobs(mode):
    base = [(ils, rep, kind) for ils in ("10M", "500K") for rep in range(1, 11) for kind in ("est", "true")]
    if mode == "c":
        return [("c", *b, cond, None) for cond in ("c2", "c4", "c8") for b in base]
    if mode == "r":
        return [("r", *b, cond, None) for cond in ("r2", "r4", "r8") for b in base]
    return [(mode, *b, cond, f) for cond in ("c4", "c8") for f in F_OV for b in base]


def summarize(mode, rows):
    bad = [r for r in rows if "error" in r]
    rows = [r for r in rows if "error" not in r]
    ok = lambda r, m: isinstance(r["score"][m], dict)
    md = [f"# CAST then GTM with a study partition from the data (gtm_studies.py, mode {mode})\n",
          "nFN (true splits missed), mean over datasets; differences paired with 95% bootstrap CI and "
          "W/T/L (GTM better / tied / worse). Core = per-study ASTRAL-III trees on single-study taxa only, taxa in "
          "several studies placed by CAST's tree. Oracle on random studies uses the random groups (not clades).\n",
          "| cond | n | taxa in several studies (mean) | exact partition | taxa misassigned (mean) | CAST | ASTRAL-III | "
          "ASTRID-SP | GTM data / CAST | GTM core / CAST | GTM oracle / CAST | data − CAST | core − CAST | "
          "core − ASTRAL-III | core resolved | core − CAST (nRF) |",
          "|---" * 16 + "|"]
    keys = sorted({(r["cond"], r["f"]) for r in rows}, key=lambda k: (k[0], k[1] or 0))
    for cond, f in keys:
        rs = [r for r in rows if r["cond"] == cond and r["f"] == f]
        fails = {m: sum(not ok(r, m) for r in rs) for m in rs[0]["score"]}
        rs = [r for r in rs if all(ok(r, m) for m in r["score"])]
        v = lambda m, k="nFN": [r["score"][m][k] for r in rs]

        def dif(a, b, k="nFN"):
            x = [p - q for p, q in zip(v(a, k), v(b, k))]
            lo, hi = boot_ci(x)
            return f"{np.mean(x):+.3f} [{lo:+.3f}, {hi:+.3f}] {sum(y < 0 for y in x)}/{sum(y == 0 for y in x)}/{sum(y > 0 for y in x)}"
        name = cond if f is None else f"{cond} f={f}"
        md.append(f"| {name} | {len(rs)} | {np.mean([r['shared'] for r in rs]):.1f} | {sum(r['exact'] for r in rs)} | "
                  f"{np.mean([r['misassigned'] for r in rs]):.2f} | " +
                  " | ".join(f"{np.mean(v(m)):.3f}" for m in ("cast", "astral", "astrid_sp", "gtm_data/cast",
                                                               "gtm_core/cast", "gtm_oracle/cast")) +
                  f" | {dif('gtm_data/cast', 'cast')} | {dif('gtm_core/cast', 'cast')} | "
                  f"{dif('gtm_core/cast', 'astral')} | {np.mean(v('gtm_core/cast', 'resolved')):.3f} | "
                  f"{dif('gtm_core/cast', 'cast', 'nRF')} |")
        if any(fails.values()):
            md.append(f"| {name} failures: " + ", ".join(f"{m} {n}" for m, n in fails.items() if n) + " |" + " |" * 15)
    md.append("")
    md.append("Assignment: " + ", ".join(f"{k} {sum(r['how'][k] for r in rows)}" for k in rows[0]["how"]) +
              f" taxa; unplaced by ASTRAL {sum(r['unplaced'] for r in rows)}; failed jobs {len(bad)}.")
    return md


def main():
    with Pool(WORKERS) as pool:
        rows = pool.map(_job, jobs(MODE), chunksize=1)
    out = OUTS[MODE]
    json.dump(rows, open(f"{R}/{out}.json", "w"), indent=1)
    md = summarize(MODE, rows)
    open(f"{R}/{out}.md", "w").write("\n".join(md) + "\n")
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
