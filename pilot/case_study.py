"""Shared method run and scoring for the biological case studies without a true tree (2026-11-15).

analyze() runs, on one gene-tree file: NJ*, BioNJ*, MVR*, released / modified / calibrated ASTRID-2, ASTRAL-III,
Asteroid -r 10 (onekp.run_methods), ASTRAL-IV, the triangle fill + FastME, and two-start CAST (cast.py: ASTRID-SP,
one-round ASTRID-Cal, CAST-SP, CAST-Cal, CAST; a tie goes to CAST-Cal). The matrix is the fixed onekp.matrix.
Scoring: monophyly of reference groups (families, genera) and nRF to a published reference tree.

Monophyly is judged on the tree restricted to the taxa that have a group label: a group S is monophyletic when
some split of the tree, intersected with the labelled taxa A, equals S or A - S. Unlabelled taxa therefore neither
help nor break a group. Same rule as upham.monophyly when every taxon is labelled.

Used by pyron.py. fish_v2.py (run first) holds its own copy of the method run, with identical calls.
"""
import os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import onekp, metrics, cast, tree_free as tf

sys.setrecursionlimit(50000)  # dendropy parses Newick recursively; 2,460-taxon trees nest deeper than 1,000

ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")


def monophyly(tree, taxa, groups):
    """groups: name -> frozenset of taxon indices (>= 2 each). Restricted to the union of all labelled taxa."""
    if not metrics.ok(tree):
        return "FAIL"
    A = frozenset().union(*groups.values())
    cut = {s & A for s in metrics.read_splits(tree, taxa)}
    mono = [g for g, S in groups.items() if len(S) >= len(A) - 1 or S in cut or A - S in cut]
    return {"monophyletic": len(mono), "groups": len(groups), "not": sorted(set(groups) - set(mono))}


def analyze(d, gf, ids, ref_file, groups, asteroid=True):
    """Run every method in run dir d on gene trees gf; groups = {"family": {...}, "genus": {...}}."""
    pre = f"{d}/m"
    D, N = onekp.matrix(gf, ids)
    off = ~np.eye(len(ids), dtype=bool)
    row = {"taxa": len(ids), "missing_frac": round(float(np.isnan(D[off]).mean()), 3)}
    trees, secs = onekp.run_methods(gf, D, N, ids, pre)
    for m in ("calpy", "calfill", "twostage"):  # superseded by the one-round ASTRID-Cal and two-start CAST below
        trees.pop(m, None); secs.pop(m, None)
    t = time.time()
    trees["astral4"], row["astral4_no_support"] = run_astral4(gf, f"{pre}.astral4.tre")
    secs["astral4"] = round(time.time() - t, 2)
    t = time.time()
    F, fb = tf.triangle_fill(D)  # as in njm_clade_extra.py
    trees["tri"], secs["tri"] = tf.fastme(F, ids, f"{pre}.tri"), round(time.time() - t, 2)
    row["tri_fallback_pairs"] = int(fb)
    Dz = D.copy()
    np.fill_diagonal(Dz, 0)
    ast = {}
    for s, fill in (("sp", lambda: cast.sp_fill(Dz)), ("cal", lambda: cast.cal_fill(Dz, ids, f"{pre}.cal"))):
        t = time.time()
        start = tf.fastme(fill(), ids, f"{pre}.astrid_{s}")
        trees[f"astrid_{s}"], secs[f"astrid_{s}"] = start, round(time.time() - t, 2)
        if start:
            t = time.time()
            trees[f"cast_{s}"], ast[s] = cast.asteroid(gf, start, f"{pre}.cast_{s}")
            secs[f"cast_{s}"] = round(time.time() - t, 2)
    if ast:
        row["cast_pick"] = max(sorted(ast), key=ast.get)  # "cal" first, so a tie goes to CAST-Cal
        trees["cast"] = trees[f"cast_{row['cast_pick']}"]
        row["asteroid_score"] = ast | {"asteroid": float(open(f"{pre}.asteroid.scores.txt").read().split()[0])}
    row["secs"] = secs
    return row | score(trees, ids, ref_file, groups)


def run_astral4(gf, out):
    """ASTRAL-IV; on the Serpentes genes it segfaults while annotating the final tree, so retry with -u 0
    (no branch lengths or support; same topology). Returns (tree path, whether the retry was needed)."""
    subprocess.run([ASTRAL4, "-t", "1", "-i", gf, "-o", out], capture_output=True)
    if metrics.ok(out):
        return out, False
    subprocess.run([ASTRAL4, "-t", "1", "-u", "0", "-i", gf, "-o", out], capture_output=True)
    return out, True


def score(trees, ids, ref_file, groups):
    row = {}
    row["groups"] = {k: len(v) for k, v in groups.items()}
    row["monophyly"] = {k: {m: monophyly(f, ids, g) for m, f in trees.items()} for k, g in groups.items() if g}
    row["reference_monophyly"] = {k: monophyly(ref_file, ids, g) for k, g in groups.items() if g}
    row["nrf_to_reference"] = {m: onekp.nrf(f, ref_file, ids) for m, f in trees.items()}
    row["nrf_to_astral"] = {m: onekp.nrf(f, trees["astral"], ids) for m, f in trees.items() if m != "astral"}
    return row
