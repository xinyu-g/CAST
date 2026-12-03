"""Loader for the bac10 datasets (Zenodo 10.5281/zenodo.6975011, Balaban et al. 2022 no-strand-bias paper).

Ten clades subsampled from the Web of Life ASTRAL tree of 10,575 prokaryotes. Each set has an all-pairs Skmer
matrix (sketch size 10 million), trees inferred from it, and the WoL reference subtree (trees/tree.nwk).

  sets 1-9   32-47 taxa, complete matrices (the authors selected them for having no missing data)
  set 10     Erysipelotrichaceae, 86 taxa, 57 saturated pairs (114 directed cells, 1.56%)

Two things the files do not announce:
  - A saturated pair is written as the literal value 5.0, not NaN or a dash, exactly as in the Columbicola Skmer
    matrix (skims/columbicola_masked.py). A loader that parses floats naively treats 57 pairs in set 10 as very
    large finite distances; the largest defined distance there is 0.51.
  - The file layout differs between sets. set1 and set10 are PHYLIP-style (a count line, then one row per taxon);
    set3 and others lead with a "sample" header row. Both are read here.
  - set2 has no dist_skmer.txt (only dist_jc, dist_jf_jc, dist_nsb, ref-dist-mat), so it has no Skmer matrix.

  python bac10.py <extracted dir>      ->  one sanity line per set
"""
import os
import sys

import numpy as np

SAT = 5.0  # Skmer's saturated-pair sentinel


def read_matrix(path, sentinel=SAT):
    """(D, taxa) with saturated cells as NaN. Handles the count-line and the 'sample'-header layouts."""
    rows = [l.split() for l in open(path) if l.strip()]
    first = rows[0]
    if len(first) == 1 and first[0].isdigit():        # PHYLIP: count line, then rows
        body, n = rows[1:], int(first[0])
    elif first[0].lower() == "sample":                # TSV with a header row of names
        body, n = rows[1:], len(first) - 1
    else:
        body, n = rows, len(rows)
    if len(body) != n:
        raise ValueError(f"{path}: header says {n} taxa, found {len(body)} rows")
    names = [r[0] for r in body]
    D = np.array([[float(x) for x in r[1:]] for r in body], dtype=float)
    if D.shape != (n, n):
        raise ValueError(f"{path}: matrix is {D.shape}, expected ({n}, {n})")
    order = sorted(range(n), key=lambda i: names[i])
    D, taxa = D[np.ix_(order, order)], [names[i] for i in order]
    D[D >= sentinel] = np.nan
    np.fill_diagonal(D, 0.0)
    D = np.minimum(D, D.T)  # the files are symmetric, but NaN propagation should not depend on the triangle
    np.fill_diagonal(D, 0.0)
    return D, taxa


def sets(root):
    """[(name, matrix path, reference tree path)] for every set with a Skmer matrix, set2 excluded."""
    out = []
    for i in list(range(1, 11)):
        d = os.path.join(root, f"set{i}")
        if not os.path.isdir(d):
            continue
        plain = os.path.join(d, "dists", "dist_skmer.txt")
        deep = os.path.join(d, "bacfinal-dists-trees", "skmer_mash", "dist_skmer.txt")
        mat = plain if os.path.exists(plain) else (deep if os.path.exists(deep) else None)
        ref = os.path.join(d, "trees", "tree.nwk")
        if mat and os.path.exists(ref):
            out.append((f"set{i}", mat, ref))
    return out


def leaves(path):
    import re
    s = open(path).read()
    return set(re.findall(r"[(,]\s*([A-Za-z0-9_.\-]+)\s*(?=[,:)])", s))


MIN_DEG = 3


def _degrees(D):
    return (~np.isnan(D)).sum(1) - 1  # exclude the diagonal


def mask_largest(D, frac, min_deg=MIN_DEG):
    """Mask the frac largest observed pairs, keeping every taxon at least min_deg observed neighbours.

    The guard matters. Masking the globally largest values without it strips every distance from the most
    divergent taxon (on Columbicola the minimum degree hits 0 at 20 percent), which disconnects the matrix and
    makes NJ*, BioNJ* and MVR* fail for a reason that has nothing to do with the fill. Real saturation removes
    distant pairs but leaves a divergent genome its near neighbours. Returns (masked matrix, pairs masked).
    """
    iu, ju = np.triu_indices(len(D), 1)
    v = D[iu, ju]
    obs = np.where(~np.isnan(v))[0]
    target = int(round(frac * len(obs)))
    order = obs[np.argsort(v[obs])[::-1]]
    M = D.copy()
    deg = _degrees(M)
    done = 0
    for p in order:
        if done >= target:
            break
        a, b = iu[p], ju[p]
        if deg[a] <= min_deg or deg[b] <= min_deg:
            continue
        M[a, b] = M[b, a] = np.nan
        deg[a] -= 1
        deg[b] -= 1
        done += 1
    return M, done


def mask_random(D, k, rng, min_deg=MIN_DEG):
    """Mask k observed pairs at random under the same degree guard, so the control is comparable."""
    iu, ju = np.triu_indices(len(D), 1)
    obs = [i for i in range(len(iu)) if not np.isnan(D[iu[i], ju[i]])]
    rng.shuffle(obs)
    M = D.copy()
    deg = _degrees(M)
    done = 0
    for p in obs:
        if done >= k:
            break
        a, b = iu[p], ju[p]
        if deg[a] <= min_deg or deg[b] <= min_deg:
            continue
        M[a, b] = M[b, a] = np.nan
        deg[a] -= 1
        deg[b] -= 1
        done += 1
    return M, done


def connected(D):
    O = ~np.isnan(D)
    seen, stack = {0}, [0]
    while stack:
        u = stack.pop()
        for v in np.where(O[u])[0]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == len(D)


def main():
    root = sys.argv[1]
    found = sets(root)
    print(f"{len(found)} sets with a Skmer matrix and a reference tree\n")
    for name, mat, ref in found:
        D, taxa = read_matrix(mat)
        off = ~np.eye(len(D), dtype=bool)
        miss = int(np.isnan(D[off]).sum() // 2)
        defined = D[off][~np.isnan(D[off])]
        L = leaves(ref)
        print(f"{name:6s} n={len(taxa):3d}  saturated pairs={miss:3d}  "
              f"max defined={defined.max():.4f}  mean={defined.mean():.4f}  "
              f"tree leaves={len(L):3d}  taxa match={'yes' if L == set(taxa) else 'NO'}")


if __name__ == "__main__":
    main()
