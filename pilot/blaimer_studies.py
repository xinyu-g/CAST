"""cast.py --studies on real data: Blaimer et al. 2023 Hymenoptera UCEs labelled by source study (2026-11-21).

Data (downloads/realdata/blaimer2023, Dryad doi:10.5061/dryad.08kprr54m file 2, downloaded by browser
2026-11-21): the 50% taxon-complete nucleotide matrix (HYM-NUC-50%.phylip, 771 taxa, 132,042 sites) cut into its 1,118
UCE loci with HYM-NUC-50%.charsets, the published SWSC-partitioned IQ-TREE tree (HYM-NUC-50%-SWSC.tre) and the sample
table (Supplementary Data 1 of the paper: family, subfamily and "Citation" per sample). Unlike GenBank supermatrices,
each sample was sequenced for all loci in one study, so every taxon belongs to exactly one study and the loci (one probe
set) are shared across studies. "this study" and "this study*" (two labs, one paper) are one study; the five
genome-derived outgroups (GCA_ accessions) are "backbone". Matrix names that differ from the table by a typo are
matched to the closest table name.
  - per-locus trees: one FastTree (GTR+Gamma) tree per locus on the taxa with >= MIN_SITES non-gap sites;
  - split genes: one FastTree tree per (locus, study) with >= 4 taxa;
  - CAST and ASTRAL-III on the per-locus trees, CAST refined with the split genes (refined-hybrid), and CAST,
    ASTRAL-III and refined CAST on the split genes, as in upham_studies.py / pyron_studies.py.
Evaluation: families and subfamilies (>= 2 taxa) monophyletic, and nRF to the published tree (concatenated ML on the
same matrix, not the truth), on the taxa in the split genes.

  python blaimer_studies.py [workers]  ->  data/full/blaimer_studies/, results/full/blaimer_studies.{json,md}
"""
import collections, difflib, json, os, re, subprocess, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 6  # spawned workers see argv rewritten by an import
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import metrics, study_refine as sr, xlsx_read
import gtm_followup as gf
from pyron_studies import mono, nrf

BL = os.path.realpath(f"{HERE}/../downloads/realdata/blaimer2023")
X = f"{BL}/extracted"
D = f"{HERE}/data/full/blaimer_studies"
R = f"{HERE}/results/full"
MIN_SITES = 20


def load():
    rows = xlsx_read.read(f"{BL}/41467_2023_36868_MOESM4_ESM.xlsx")["Supplementary Data 1"]
    hdr = rows[1]
    sheet = {r[0].strip(): r + [""] * 10 for r in rows[2:] if r and r[0] and len(r) > 7 and r[1]}
    ci, fi, si = hdr.index("Citation"), hdr.index("Family"), hdr.index("Subfamily/Tribe")
    seqs = {}
    for line in open(f"{X}/HYM-NUC-50%.phylip").readlines()[1:]:
        f = line.split()
        if len(f) == 2:
            seqs[f[0]] = f[1]
    free = sorted(set(sheet) - set(seqs))
    info, matched = {}, {}
    for t in sorted(seqs):
        key = t if t in sheet else None
        if key is None and "_GCA_" not in t:
            norm = lambda s: re.sub(r"[^a-z0-9]", "", s.lower())
            m = difflib.get_close_matches(norm(t), [norm(x) for x in free], n=1, cutoff=0.8)
            key = next(x for x in free if norm(x) == m[0]) if m else None
            matched[t] = key
        if key is None:  # genome-derived outgroups (GCA_)
            name = t.split("_GCA_")[0]
            row = sheet.get(name, [name, "", "", "", "", "", "", ""] + [""] * 10)
            info[t] = {"study": "backbone", "family": row[fi] or None, "subfamily": None}
            continue
        r = sheet[key]
        st = r[ci].strip().rstrip("*").strip() or "backbone"
        info[t] = {"study": st, "family": r[fi].strip() or None, "subfamily": (r[si].strip() or None)}
    loci = []
    for l in open(f"{X}/HYM-NUC-50%.charsets"):
        if l.startswith("charset"):
            name = re.search(r"'(.+?)'", l).group(1).replace(".nexus", "")
            loci.append((name, [(int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)", l.split("=")[1])]))
    return seqs, info, loci, matched


def ft(args):
    fa, tre = args
    if not metrics.ok(tre):
        subprocess.run(f"FastTree -nt -gtr -gamma -quiet '{fa}' > '{tre}'", shell=True, capture_output=True)
    return open(tre).read().strip() if metrics.ok(tre) else None


def main():
    os.makedirs(f"{D}/loci", exist_ok=True)
    os.makedirs(f"{D}/split", exist_ok=True)
    seqs, info, loci, matched = load()
    names = sorted(seqs)
    ids = {t: f"t{i:04d}" for i, t in enumerate(names)}
    iinfo = {ids[t]: info[t] for t in names}
    json.dump({"ids": ids, "matched_by_closest_name": matched}, open(f"{D}/taxa.json", "w"), indent=1)
    jobs_l, jobs_s, keys = [], [], []
    for name, rng in loci:
        aln = {}
        for t in names:
            s = "".join(seqs[t][a - 1:b] for a, b in rng)
            if sum(c not in "-?Nn" for c in s) >= MIN_SITES:
                aln[ids[t]] = s
        if len(aln) < 4:
            continue
        fa = f"{D}/loci/{name}.fa"
        if not os.path.exists(fa):
            open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in sorted(aln.items())))
        jobs_l.append((fa, fa[:-3] + ".tre"))
        by = collections.defaultdict(dict)
        for i, s in aln.items():
            by[iinfo[i]["study"]][i] = s
        for st, a in sorted(by.items()):
            if len(a) >= 4:
                fa = f"{D}/split/{name}.{re.sub(r'[^A-Za-z0-9]+', '_', st)}.fa"
                if not os.path.exists(fa):
                    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in sorted(a.items())))
                jobs_s.append((fa, fa[:-3] + ".tre"))
                keys.append((name, st, frozenset(a)))
    with Pool(WORKERS) as pool:
        lt = pool.map(ft, jobs_l, chunksize=4)
        stt = pool.map(ft, jobs_s, chunksize=16)
    genes = f"{D}/genes.tre"
    open(genes, "w").write("\n".join(t for t in lt if t) + "\n")
    studies = {s: f"s{i:02d}" for i, s in enumerate(sorted({k[1] for k in keys} - {"backbone"}))}
    studies["backbone"] = "backbone"
    ok = [(k, t) for k, t in zip(keys, stt) if t]
    sgenes, lab = f"{D}/genes_split.tre", f"{D}/genes_split.studies"
    open(sgenes, "w").write("\n".join(t for _, t in ok) + "\n")
    labels = [studies[k[1]] for k, _ in ok]
    open(lab, "w").write("\n".join(labels) + "\n")
    json.dump({v: k for k, v in studies.items()}, open(f"{D}/studies.json", "w"), indent=1)
    split_taxa = sorted(set().union(*[k[2] for k, _ in ok]))
    print(f"loci {len(lt)} ({sum(t is None for t in lt)} failed), split genes {len(ok)}, studies {len(studies)}, "
          f"split taxa {len(split_taxa)}", flush=True)
    # CAST / ASTRAL-III on per-locus trees and on split genes
    for pre, g, extra in (("locus", genes, []), ("split", sgenes, ["--studies", lab])):
        if not metrics.ok(f"{D}/{pre}.cast.tre"):
            subprocess.run([sys.executable, f"{HERE}/cast.py", g, f"{D}/{pre}", *extra], capture_output=True, text=True)
        if not metrics.ok(f"{D}/{pre}.astral.tre"):
            with open(f"{D}/{pre}.astral.log", "w") as log:
                subprocess.run(["java", "-Xmx16g", "-jar", sr.ASTRAL_JAR, "-i", g, "-o", f"{D}/{pre}.astral.tre"],
                               stdout=subprocess.DEVNULL, stderr=log)
        print("done", pre, flush=True)
    trees = {"cast_locus": f"{D}/locus.cast.tre", "astral_locus": f"{D}/locus.astral.tre"}
    trees["refined_hybrid"], info_h = sr.refine(sgenes, labels, trees["cast_locus"], f"{D}/hybrid")
    info_s = json.load(open(f"{D}/split.cast.json")).get("refine", {})
    trees["cast_split"] = f"{D}/split.cast.tre"
    trees["refined_split"] = f"{D}/split.refined.tre" if info_s.get("used") else f"{D}/split.cast.tre"
    trees["astral_split"] = f"{D}/split.astral.tre"
    # published tree relabelled
    pub = gf.utree(f"{X}/HYM-NUC-50%-SWSC.tre")
    for leaf in pub.leaf_node_iter():
        leaf.taxon.label = ids[leaf.taxon.label]
    pub_f = f"{D}/published.tre"
    open(pub_f, "w").write(pub.as_string(schema="newick", suppress_rooting=True, suppress_edge_lengths=True,
                                         suppress_internal_node_labels=True).replace("'", ""))
    pub_taxa = {l.taxon.label for l in pub.leaf_node_iter()}
    common = sorted(set(split_taxa) & pub_taxa)
    grp = {}
    for k in ("family", "subfamily"):
        g = collections.defaultdict(set)
        for i in common:
            if iinfo[i][k]:
                g[iinfo[i][k]].add(i)
        grp[k] = {a: frozenset(b) for a, b in g.items() if len(b) >= 2}
    # per-study clade check on the published tree: is each study one side of a split?
    pc = gf.restrict(pub_f, common, f"{D}/eval.published.common.tre")
    st_groups = collections.defaultdict(set)
    for i in common:
        st_groups[iinfo[i]["study"]].add(i)
    st_groups = {a: frozenset(b) for a, b in st_groups.items() if len(b) >= 2}
    row = {"taxa": len(names), "loci": len(lt), "split_genes": len(ok), "split_taxa": len(split_taxa),
           "common_taxa": len(common), "studies": {s: sum(1 for t in names if info[t]["study"] == s) for s in studies},
           "studies_monophyletic_in_published": mono(pc, common, st_groups), "studies_ge2": len(st_groups),
           "groups": {k: len(v) for k, v in grp.items()}, "refine_hybrid": info_h, "refine_split": info_s,
           "matched_by_closest_name": matched, "common": {}}
    for m, t in list(trees.items()) + [("published", pub_f)]:
        if not metrics.ok(t):
            row["common"][m] = "FAIL"
            continue
        rt = gf.restrict(t, common, f"{D}/eval.{m}.common.tre")
        row["common"][m] = {k: mono(rt, common, grp[k]) for k in grp}
        row["common"][m]["nrf_published"] = nrf(rt, pc, common)
    row["nrf_refined_vs_cast"] = {"hybrid": nrf(trees["refined_hybrid"], trees["cast_locus"], sorted(ids.values())),
                                  "split": nrf(trees["refined_split"], trees["cast_split"], split_taxa)}
    json.dump(row, open(f"{R}/blaimer_studies.json", "w"), indent=1)
    ms = ["cast_locus", "astral_locus", "refined_hybrid", "cast_split", "astral_split", "refined_split", "published"]
    cell = lambda c: "FAIL" if c == "FAIL" else f"{c['family']} / {c['subfamily']}, {c['nrf_published']:.3f}"
    md = ["# cast.py --studies on Blaimer et al. 2023 Hymenoptera UCEs labelled by study (blaimer_studies.py)\n",
          f"{len(common)} common taxa, {row['loci']} loci, {row['split_genes']} split genes. Families "
          f"({row['groups']['family']}) / subfamilies ({row['groups']['subfamily']}) monophyletic, then nRF to the "
          f"published SWSC IQ-TREE tree. Studies (>= 2 taxa) monophyletic in the published tree: "
          f"{row['studies_monophyletic_in_published']} of {row['studies_ge2']}.\n",
          "| " + " | ".join(ms) + " |", "|---" * len(ms) + "|",
          "| " + " | ".join(cell(row["common"][m]) for m in ms) + " |", "",
          f"Studies (taxa): {row['studies']}", "",
          f"nRF refined vs CAST: hybrid {row['nrf_refined_vs_cast']['hybrid']:.3f}, split "
          f"{row['nrf_refined_vs_cast']['split']:.3f}", "", f"hybrid refine: {info_h}", "", f"split refine: {info_s}"]
    open(f"{R}/blaimer_studies.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
