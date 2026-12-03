"""cast.py --studies on real data: the Pyron et al. 2013 squamate supermatrix labelled by source study (2026-11-20).

Pyron's matrix (Dryad doi:10.5061/dryad.82h0m, Squamata_10_28.phy: 4,162 taxa x 12 genes, 12,896 sites) was
assembled from GenBank, one sequence per species and gene. The accession appendix (1471-2148-13-93-S2.docx, table
extracted to JSON) gives the accession of every cell, and pyron_fetch.py fetched the GenBank record of each accession
(user-approved NCBI queries). The study of a sequence is the title of its first published reference ("Direct
Submission" entries fall back to the submitting authors); the NCBI lineage gives family and subfamily. For one clade
at a time (a name in the NCBI lineage, e.g. Gekkota):
  - per-gene trees: one FastTree (GTR+Gamma) tree per gene on the clade's taxa with >= 100 non-gap sites; the five
    mitochondrial genes are kept as separate genes, as in Pyron's partitioning (they are one linked locus, which
    the summary methods do not model);
  - split genes: one FastTree tree per (gene, study) with >= 4 taxa;
  - CAST and ASTRAL-III on the per-gene trees, CAST refined with the split genes (refined-hybrid), and CAST,
    ASTRAL-III and refined CAST on the split genes alone, as in upham_studies.py.
Evaluation: families, subfamilies and genera (>= 2 taxa) recovered as monophyletic, and nRF to Pyron's published ML
tree (squam_shl_names.tre, matrix names mapped to tree names with the appendix's name table) restricted to the
common taxa. The published tree is an estimate from the same data (concatenated ML), not the truth.

  python pyron_studies.py CLADE [CLADE ...]  ->  data/full/pyron_studies_<CLADE>/, results/full/pyron_studies.{json,md}
"""
import collections, json, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
CLADES = sys.argv[1:] or ["Gekkota", "Scinciformata", "Laterata", "Iguania"]
sys.path.insert(0, HERE)
import metrics, study_refine as sr
import gtm_followup as gf

PY = os.path.realpath(f"{HERE}/../downloads/realdata/pyron2013")
R = f"{HERE}/results/full"
ROWS = os.environ.get("PYRON_ROWS", f"{PY}/accessions/rows.json")
MIN_SITES = 100
GENES = [("12S", 1, 1395), ("16S", 1396, 3365), ("BDNF", 3366, 4079), ("CMOS", 4080, 4982), ("cytb", 4983, 5982),
         ("ND2", 5983, 6942), ("ND4", 6943, 7638), ("NT3", 7639, 8313), ("PDC", 8314, 8708), ("R35", 8709, 9476),
         ("RAG1", 9477, 12176), ("RAG2", 12177, 12896)]
# NO_MITO=1 (2026-11-28): drop the five linked mitochondrial genes, as in pyron.py and fish_v2.py, so that the study
# runs use the same loci as the squamate case study; outputs get the suffix _nomito.
NO_MITO = os.environ.get("NO_MITO") == "1"
SUF = "_nomito" if NO_MITO else ""
if NO_MITO:
    GENES = [g for g in GENES if g[0] not in {"12S", "16S", "cytb", "ND2", "ND4"}]


def load():
    rows = json.load(open(ROWS))
    table = [r for r in rows if len(r) == 13]
    header, table = table[0], table[1:]
    acc = {r[0].replace(" ", "_"): {header[j]: r[j].replace(" ", "_") for j in range(1, 13) if r[j] not in ("--", "")}
           for r in table}
    rename = {a.replace(" ", "_"): b.replace(" ", "_") for a, b in (r for r in rows if len(r) == 2)
              if a and a != "Matrix"}
    recs = json.load(open(f"{PY}/ncbi/records.json"))
    by_base = {k.split(".")[0]: v for k, v in recs.items()}
    seqs = {}
    for line in list(open(f"{PY}/extracted/Squamata_10_28.phy"))[1:]:
        f = line.split()
        if len(f) == 2:
            seqs[f[0]] = f[1]
    return acc, rename, by_base, seqs


def study_of(rec):
    if rec is None:
        return None
    for r in rec["refs"]:
        if r["title"] and r["title"].lower() != "direct submission":
            return re.sub(r"\W+", " ", r["title"].lower()).strip()
    return "unpublished: " + (rec["refs"][0]["authors"] if rec["refs"] else "?")


def taxonomy(taxon, acc, by_base):
    """Majority family, subfamily and lineage over the taxon's GenBank records."""
    lins = [by_base[a.split(".")[0]]["lineage"] for a in acc.get(taxon, {}).values()
            if a.split(".")[0] in by_base and by_base[a.split(".")[0]].get("lineage")]
    pick = lambda suf: collections.Counter(next((x for x in l if x.endswith(suf)), None) for l in lins).most_common(1)
    fam, sub = pick("idae"), pick("inae")
    return (fam[0][0] if fam else None), (sub[0][0] if sub else None), set().union(*map(set, lins)) if lins else set()


def fasttree(seqs, fa, tre):
    if not metrics.ok(tre):
        open(fa, "w").write("".join(f">{t}\n{s}\n" for t, s in sorted(seqs.items())))
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{fa}' > '{tre}'", shell=True, capture_output=True)
    return open(tre).read().strip()


def groups(ids, info, key):
    g = collections.defaultdict(set)
    for i in ids:
        if info[i][key]:
            g[info[i][key]].add(i)
    return {k: frozenset(v) for k, v in g.items() if len(v) >= 2}


def mono(tree, taxa, grp):
    if not metrics.ok(tree):
        return "FAIL"
    idx = {t: i for i, t in enumerate(taxa)}
    splits = metrics.read_splits(tree, taxa)
    full = frozenset(range(len(taxa)))
    n = 0
    for S in grp.values():
        S = frozenset(idx[t] for t in S)
        n += len(S) >= len(taxa) - 1 or S in splits or (full - S) in splits
    return n


def nrf(a, b, taxa):
    sa, sb = metrics.read_splits(a, taxa), metrics.read_splits(b, taxa)
    return round((len(sa - sb) + len(sb - sa)) / (2 * (len(taxa) - 3)), 4)


def run(clade, acc, rename, by_base, seqs):
    d = f"{HERE}/data/full/pyron_studies{SUF}_{clade}"
    os.makedirs(d, exist_ok=True)
    names = sorted(t for t in seqs if clade in taxonomy(t, acc, by_base)[2])
    ids = {t: f"t{i:04d}" for i, t in enumerate(names)}
    info = {}
    for t, i in ids.items():
        fam, sub, _ = taxonomy(t, acc, by_base)
        info[i] = {"name": t, "family": fam, "subfamily": sub, "genus": t.split("_")[0]}
    per_gene, split, how = {}, collections.defaultdict(dict), collections.Counter()
    for g, a, b in GENES:
        for t, i in ids.items():
            s = seqs[t][a - 1:b]
            if sum(c not in "-?Nn" for c in s) < MIN_SITES:
                continue
            per_gene.setdefault(g, {})[i] = s
            a_ = acc.get(t, {}).get(g)
            rec = by_base.get(a_.split(".")[0]) if a_ else None
            st = study_of(rec)
            if a_ and a_[:3] in ("XM_", "NM_", "NC_", "XR_", "NR_"):
                st = "backbone"; how["RefSeq/genome backbone"] += 1
            elif st is None:
                st = f"unlabelled:{a_}"; how["unlabelled"] += 1
            else:
                how["published" if not st.startswith("unpublished") else "direct submission only"] += 1
            split[(g, st)][i] = s
    # per-gene trees and CAST / ASTRAL-III on them
    genes = f"{d}/genes.tre"
    if not metrics.ok(genes):
        lines = [fasttree(s, f"{d}/{g}.fa", f"{d}/{g}.tre") for g, s in per_gene.items() if len(s) >= 4]
        open(genes, "w").write("\n".join(lines) + "\n")
    if not metrics.ok(f"{d}/locus.cast.tre"):
        subprocess.run([sys.executable, f"{HERE}/cast.py", genes, f"{d}/locus"], capture_output=True, text=True)
    if not metrics.ok(f"{d}/locus.astral.tre"):
        with open(f"{d}/locus.astral.log", "w") as log:
            subprocess.run(["java", "-Xmx8g", "-jar", sr.ASTRAL_JAR, "-i", genes, "-o", f"{d}/locus.astral.tre"],
                           stdout=subprocess.DEVNULL, stderr=log)
    # split genes
    keys = sorted(k for k, v in split.items() if len(v) >= 4)
    studies = {s: f"s{i:03d}" for i, s in enumerate(sorted({s for _, s in keys} - {"backbone"}))}
    studies["backbone"] = "backbone"
    lines = [fasttree(split[(g, s)], f"{d}/{g}.{studies[s]}.fa", f"{d}/{g}.{studies[s]}.tre") for g, s in keys]
    labels = [studies[s] for _, s in keys]
    sgenes, lab = f"{d}/genes_split.tre", f"{d}/genes_split.studies"
    open(sgenes, "w").write("\n".join(lines) + "\n")
    open(lab, "w").write("\n".join(labels) + "\n")
    json.dump({v: k for k, v in studies.items()}, open(f"{d}/studies.json", "w"), indent=1)
    split_taxa = sorted({t for k in keys for t in split[k]})
    trees = {"cast_locus": f"{d}/locus.cast.tre", "astral_locus": f"{d}/locus.astral.tre"}
    trees["refined_hybrid"], info_h = sr.refine(sgenes, labels, trees["cast_locus"], f"{d}/hybrid")
    if not metrics.ok(f"{d}/split.cast.tre"):
        subprocess.run([sys.executable, f"{HERE}/cast.py", sgenes, f"{d}/split", "--studies", lab],
                       capture_output=True, text=True)
    info_s = json.load(open(f"{d}/split.cast.json")).get("refine", {})
    trees["cast_split"] = f"{d}/split.cast.tre"
    trees["refined_split"] = f"{d}/split.refined.tre" if info_s.get("used") else f"{d}/split.cast.tre"
    if not metrics.ok(f"{d}/split.astral.tre"):
        with open(f"{d}/split.astral.log", "w") as log:
            subprocess.run(["java", "-Xmx8g", "-jar", sr.ASTRAL_JAR, "-i", sgenes, "-o", f"{d}/split.astral.tre"],
                           stdout=subprocess.DEVNULL, stderr=log)
    trees["astral_split"] = f"{d}/split.astral.tre"
    # published tree on the clade, relabelled to ids
    tname = {rename.get(t, t): i for t, i in ids.items()}
    pub = gf.utree(f"{PY}/extracted/squam_shl_names.tre")
    pub.retain_taxa_with_labels([l for l in tname if l in {x.label for x in pub.taxon_namespace}])
    for leaf in pub.leaf_node_iter():
        leaf.taxon.label = tname[leaf.taxon.label]
    pub_f = f"{d}/published.tre"
    open(pub_f, "w").write(pub.as_string(schema="newick", suppress_rooting=True, suppress_edge_lengths=True,
                                         suppress_internal_node_labels=True).replace("'", ""))
    pub_taxa = {l.taxon.label for l in pub.leaf_node_iter()}
    row = {"clade": clade, "taxa": len(names), "genes": len(per_gene), "split_taxa": len(split_taxa),
           "split_genes": len(keys), "studies": len(studies), "labels": dict(how), "published_taxa": len(pub_taxa),
           "refine_hybrid": info_h, "refine_split": info_s,
           "genes_per_study": sorted(collections.Counter(labels).values(), reverse=True)[:10],
           "largest_study_taxa": max(len(set().union(*[split[k] for k in keys if k[1] == s]))
                                     for s in studies if s != "backbone"),
           "common": {}}
    common = sorted(set(split_taxa) & pub_taxa)
    grp = {k: groups(common, info, k) for k in ("family", "subfamily", "genus")}
    row["groups"] = {k: len(v) for k, v in grp.items()}
    row["common_taxa"] = len(common)
    pub_c = gf.restrict(pub_f, common, f"{d}/eval.published.common.tre")
    for m, t in list(trees.items()) + [("published", pub_f)]:
        if not metrics.ok(t):
            row["common"][m] = "FAIL"
            continue
        rt = gf.restrict(t, common, f"{d}/eval.{m}.common.tre")
        row["common"][m] = {k: mono(rt, common, grp[k]) for k in grp}
        row["common"][m]["nrf_published"] = nrf(rt, pub_c, common)
    row["nrf_refined_vs_cast"] = {"hybrid": nrf(trees["refined_hybrid"], trees["cast_locus"], sorted(ids.values())),
                                  "split": nrf(trees["refined_split"], trees["cast_split"], split_taxa)}
    print(json.dumps({k: row[k] for k in ("clade", "taxa", "split_taxa", "split_genes", "studies", "common")}),
          flush=True)
    return row


def main():
    data = load()
    rows = [run(c, *data) for c in CLADES]
    out = f"{R}/pyron_studies{SUF}.json"
    old = {r["clade"]: r for r in json.load(open(out))} if os.path.exists(out) else {}
    old.update({r["clade"]: r for r in rows})
    rows = list(old.values())
    json.dump(rows, open(out, "w"), indent=1)
    ms = ["cast_locus", "astral_locus", "refined_hybrid", "cast_split", "astral_split", "refined_split", "published"]
    md = ["# cast.py --studies on the Pyron et al. 2013 squamate genes labelled by study (pyron_studies.py)\n",
          "All trees restricted to the taxa in the split genes that are also in the published tree. Cells: families / "
          "subfamilies / genera (>= 2 taxa) monophyletic, then nRF to the published concatenated ML tree. locus = one "
          "FastTree gene tree per gene; split = one per (gene, study); refined_hybrid = per-gene CAST refined with the "
          "split genes.\n",
          "| clade | taxa (common) | genes / split genes | studies (largest, taxa) | groups fam / subfam / gen | "
          + " | ".join(ms) + " |", "|---" * (5 + len(ms)) + "|"]
    for r in rows:
        def cell(m):
            c = r["common"][m]
            return "FAIL" if c == "FAIL" else f"{c['family']} / {c['subfamily']} / {c['genus']}, {c['nrf_published']:.3f}"
        md.append(f"| {r['clade']} | {r['taxa']} ({r['common_taxa']}) | {r['genes']} / {r['split_genes']} | {r['studies']} ({r['largest_study_taxa']}) | "
                  f"{r['groups']['family']} / {r['groups']['subfamily']} / {r['groups']['genus']} | "
                  + " | ".join(cell(m) for m in ms) + " |")
    md += ["", "Labels and refinement:\n"]
    for r in rows:
        md.append(f"- {r['clade']}: labels {r['labels']}; genes per study (top 10) {r['genes_per_study']}; nRF refined "
                  f"vs CAST: hybrid {r['nrf_refined_vs_cast']['hybrid']:.3f}, split {r['nrf_refined_vs_cast']['split']:.3f}; "
                  f"hybrid {r['refine_hybrid']}; split {r['refine_split']}")
    open(f"{R}/pyron_studies{SUF}.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
