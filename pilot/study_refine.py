"""Study refinement of a CAST tree (2026-11-18; the "core variant").

Input: the gene trees (one Newick per line), one study label per gene line ("backbone" for genes that belong to no
study), and CAST's tree. Steps:
  1. A taxon found in the genes of exactly one study is a core taxon of that study; every other taxon (in genes of
     several studies, or in backbone genes only) is shared.
  2. For each study with >= 2 core taxa: ASTRAL-III on the genes restricted to the core taxa plus the study's
     outgroups (taxa of genes in which more than half the taxa are core taxa of the study), pruned to the core taxa.
     Groups of <= 3 taxa become stars. Core taxa ASTRAL cannot place, and every shared taxon, become single-taxon
     constraint trees.
  3. GTM (external/GTM, via gtm_run.py) merges the constraint trees with CAST's tree as the guide.
  4. Polytomies left by GTM are resolved with CAST's tree: first its splits compatible with GTM's tree, then, for each
     remaining polytomy, CAST's tree restricted to one representative taxon per branch around it.
Taxa of CAST's tree that are in no labelled gene (2026-11-19) are treated like shared taxa, so the labelled genes may
be a subset of the genes CAST was run on. Falls back to CAST's tree (with the reason recorded) when there are no labels, fewer than two studies with >= 4 core
taxa, or GTM fails.

  refine(genes, labels, cast_tree, prefix) -> (final tree path, info dict)
  resolve_with(tree_path, guide_path, out) -> (out, resolved fraction before, after pass 1, after pass 2)
"""
import os, subprocess, sys
import dendropy

HERE = os.path.dirname(os.path.abspath(__file__))
GTM_RUN = f"{HERE}/gtm_run.py"
ASTRAL_JAR = f"{sys.prefix}/share/astral-tree-5.7.8-1/astral.5.7.8.jar"
MIN_CORE = 4


def _newick(t):
    return t.as_string(schema="newick", suppress_edge_lengths=True, suppress_internal_node_labels=True,
                       suppress_rooting=True).strip()


def _read(path_or_str, tns=None, data=False):
    kw = {"data": path_or_str} if data else {"path": path_or_str}
    return dendropy.Tree.get(**kw, schema="newick", rooting="force-unrooted", preserve_underscores=True,
                             taxon_namespace=tns)


def read_labels(path):
    return [l.strip() for l in open(path) if l.strip()]


def core_taxa(gene_sets, labels):
    """{study: sorted core taxa}, sorted shared taxa."""
    studies = sorted({s for s in labels if s != "backbone"})
    member = {}
    for labs, s in zip(gene_sets, labels):
        for t in labs:
            member.setdefault(t, set())
            if s != "backbone":
                member[t].add(s)
    core = {s: sorted(t for t, m in member.items() if m == {s}) for s in studies}
    shared = sorted(t for t, m in member.items() if len(m) != 1)
    return core, shared


def outgroups(gene_sets, S):
    S, out = set(S), set()
    for labs in gene_sets:
        if len(labs & S) * 2 > len(labs):
            out |= labs - S
    return sorted(out)


def constraint_tree(gene_trees, gene_sets, S, extra, pre):
    """ASTRAL-III on the genes restricted to S + extra, pruned to S. Returns the constraint-tree paths (the tree on S,
    then one single-taxon tree per taxon of S that ASTRAL could not place) and the number of such taxa."""
    keep = set(S) | set(extra)
    lines = []
    for t, labs in zip(gene_trees, gene_sets):
        if len(labs & keep) >= 4:
            u = t.clone(depth=1)
            u.retain_taxa_with_labels(labs & keep)
            lines.append(_newick(u))
    path = f"{pre}.tre"
    if len(S) <= 3 or not lines:
        open(path, "w").write(("(" + ",".join(S) + ");" if len(S) > 1 else f"{S[0]};") + "\n")
        return [path], 0
    open(f"{pre}.genes.tre", "w").write("\n".join(lines) + "\n")
    with open(f"{pre}.astral.log", "w") as log:
        subprocess.run(["java", "-Xmx8g", "-jar", ASTRAL_JAR, "-i", f"{pre}.genes.tre", "-o", f"{pre}.astral.tre"],
                       stdout=subprocess.DEVNULL, stderr=log)
    t = _read(f"{pre}.astral.tre")
    present = {l.taxon.label for l in t.leaf_node_iter()}
    t.retain_taxa_with_labels(present & set(S))
    open(path, "w").write(_newick(t) + "\n")
    paths = [path]
    for k, x in enumerate(sorted(set(S) - present)):
        paths.append(f"{pre}.single{k}.tre")
        open(paths[-1], "w").write(f"{x};\n")
    return paths, len(paths) - 1


def gtm(guide, ctrees, out):
    r = subprocess.run([sys.executable, GTM_RUN, "-s", guide, "-t", *ctrees, "-o", out], capture_output=True, text=True)
    ok = r.returncode == 0 and os.path.exists(out) and os.path.getsize(out) > 0
    return (out if ok else None), r.stderr[-500:]


def _splits(tree):
    """Nontrivial bipartitions of an unrooted tree as normalized bitmasks."""
    tree.encode_bipartitions()
    full = tree.seed_node.edge.bipartition.leafset_bitmask
    out = set()
    for e in tree.postorder_edge_iter():
        b = e.bipartition
        if e.tail_node is None or b.is_trivial():
            continue
        m = b.split_bitmask
        out.add(m if not m & 1 else full ^ m)
    return out, full


def _compatible(a, b, full):
    return not (a & b) or not (a & ~b & full) or not (b & ~a & full) or (a | b) == full


def _representative_splits(tree, guide_splits, full):
    """For each polytomy, the splits of the guide restricted to one representative leaf per branch around it (the
    leaf with the lowest bit), mapped back to unions of whole branches. The guide is binary, so this resolves every
    polytomy; each new split is a union of branches of one node, so it is compatible with the tree and with the
    splits added at other nodes."""
    tree.encode_bipartitions()
    add = set()
    for v in tree.postorder_internal_node_iter():
        nb = [c.edge.bipartition.leafset_bitmask for c in v.child_node_iter()]
        if v.parent_node is not None:
            nb.append(full ^ v.edge.bipartition.leafset_bitmask)
        if len(nb) <= 3:
            continue
        reps = [m & -m for m in nb]
        for gsplit in guide_splits:
            side = [i for i, r in enumerate(reps) if gsplit & r]
            if 2 <= len(side) <= len(nb) - 2:
                s = 0
                for i in side:
                    s |= nb[i]
                add.add(s if not s & 1 else full ^ s)
    return add


def resolve_with(tree_path, guide_path, out):
    """Resolve the polytomies of a tree with a binary guide on the same taxa, in two passes: (1) add every split of
    the guide compatible with all splits of the tree; (2) resolve each remaining polytomy as the guide restricted to
    one representative per branch (_representative_splits). Every split of the input tree is kept. Returns (out,
    resolved fraction of the input, after pass 1, after pass 2), resolved fraction = nontrivial splits / (n - 3)."""
    tns = dendropy.TaxonNamespace()
    t = _read(tree_path, tns)
    g = _read(guide_path, tns)
    assert {l.taxon.label for l in t.leaf_node_iter()} == {l.taxon.label for l in g.leaf_node_iter()}
    ts, full = _splits(t)
    gs, _ = _splits(g)
    n = max(1, bin(full).count("1") - 3)
    # splits of one tree are pairwise compatible, so tree splits plus the compatible guide splits form a tree
    s1 = ts | {s for s in gs - ts if all(_compatible(s, x, full) for x in ts)}
    r = dendropy.Tree.from_split_bitmasks(s1, taxon_namespace=tns, is_rooted=False)
    s2 = s1 | _representative_splits(r, gs, full)
    r = dendropy.Tree.from_split_bitmasks(s2, taxon_namespace=tns, is_rooted=False)
    open(out, "w").write(_newick(r) + "\n")
    return out, len(ts) / n, len(s1) / n, len(s2) / n


def refine(genes, labels, cast_tree, prefix):
    gene_trees = [_read(line, data=True) for line in open(genes) if line.strip()]
    info = {"used": False}
    if labels is None or not any(s != "backbone" for s in labels):
        info["reason"] = "no study labels"
        return cast_tree, info
    if len(labels) != len(gene_trees):
        raise ValueError(f"{len(labels)} study labels for {len(gene_trees)} gene trees")
    gene_sets = [{l.taxon.label for l in t.leaf_node_iter()} for t in gene_trees]
    core, shared = core_taxa(gene_sets, labels)
    guide = {l.taxon.label for l in _read(cast_tree).leaf_node_iter()}
    extra = sorted(guide - set().union(*gene_sets))  # guide taxa in no labelled gene: placed by the guide
    info |= {"studies": len(core), "core_sizes": sorted((len(v) for v in core.values()), reverse=True),
             "shared": len(shared), "guide_only": len(extra)}
    shared = shared + extra
    if sum(len(v) >= MIN_CORE for v in core.values()) < 2:
        info["reason"] = f"fewer than two studies with >= {MIN_CORE} core taxa"
        return cast_tree, info
    os.makedirs(f"{prefix}.refine", exist_ok=True)
    ctrees, unplaced = [], 0
    for i, (s, S) in enumerate(sorted(core.items())):
        if len(S) >= 2:
            p, n = constraint_tree(gene_trees, gene_sets, S, outgroups(gene_sets, S), f"{prefix}.refine/core{i}")
            ctrees += p
            unplaced += n
        elif S:
            shared.append(S[0])  # a study with one core taxon: let the guide place it
    for k, t in enumerate(sorted(shared)):
        ctrees.append(f"{prefix}.refine/single{k}.tre")
        open(ctrees[-1], "w").write(f"{t};\n")
    info["unplaced_by_astral"] = unplaced
    out, err = gtm(cast_tree, ctrees, f"{prefix}.gtm.tre")
    if out is None:
        info["reason"] = "GTM failed: " + err.strip().splitlines()[-1] if err.strip() else "GTM failed"
        return cast_tree, info
    want = set().union(*gene_sets) | guide
    got = {l.taxon.label for l in _read(out).leaf_node_iter()}
    if got != want or guide != want:  # GTM silently drops taxa missing from the guide
        info["reason"] = f"taxon mismatch: GTM tree {len(got)}, guide {len(guide)}, gene trees {len(want)} taxa"
        return cast_tree, info
    final, before, mid, after = resolve_with(out, cast_tree, f"{prefix}.refined.tre")
    info |= {"used": True, "resolved_gtm": round(before, 4), "resolved_compatible": round(mid, 4),
             "resolved_final": round(after, 4)}
    return final, info
