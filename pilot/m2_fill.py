"""M2: robust four-point completion of a missing distance cell, as a BASELINE.

Prior art (checked 2026-11-10): estimating missing cells from the
four-point condition is Landry et al. 1996, and Makarenkov & Lapointe 2004 combine it with ultrametric completion
and weighted least-squares fitting. ape::additive is that method. So M2 is not a new method. It is built here
because the strict version failed on 597/600 SimPhy runs and on every NJMerge and 1KP run, and a result that
rests on one strict implementation is weak: a robust version makes "classical completion does not work under
study-combination missingness" a fair statement rather than an implementation artefact.

The rule. For a missing pair (u, v) and a witness pair (x, y) with d_ux, d_uy, d_vx, d_vy, d_xy all observed, the
four-point condition on an additive metric says the three pairings
    d_uv + d_xy,  d_ux + d_vy,  d_uy + d_vx
have the property that the two largest are equal. Writing S1 = d_ux + d_vy and S2 = d_uy + d_vx:
  - if S1 != S2, the quartet topology is ux|vy or uy|vx, the largest of S1, S2 is the tied maximum, and
        d_uv = max(S1, S2) - d_xy                                            (exact on an additive metric)
  - if S1 == S2, the topology is uv|xy, d_uv + d_xy is the maximum, and the formula only gives an upper bound
    (it overestimates by twice the internal edge).
Landry's strict rule needs a quadruple with exactly one missing entry and takes it as exact. Here every usable
witness pair votes, quartets with |S1 - S2| below a tolerance are dropped as uninformative (they are the uv|xy
case, which biases upward), and the estimate is the median of the votes. Pairs with no usable witness fall back
to the caller's fill.

  python m2_fill.py        ->  self-test on a random additive tree (exactness, and recovery under masking)
"""
import numpy as np

__all__ = ["fourpoint_fill", "fourpoint_estimates"]


def fourpoint_estimates(D, u, v, tol_frac=0.05, max_witness=None, rng=None):
    """Every usable witness pair's four-point estimate of d_uv. Observed cells only."""
    n = len(D)
    others = [x for x in range(n) if x != u and x != v and not np.isnan(D[u, x]) and not np.isnan(D[v, x])]
    if max_witness and len(others) > max_witness:
        rng = rng or np.random.default_rng(0)
        others = list(rng.choice(others, max_witness, replace=False))
    est, scale = [], np.nanmedian(D)
    tol = tol_frac * scale
    for i, x in enumerate(others):
        for y in others[i + 1:]:
            if np.isnan(D[x, y]):
                continue
            s1 = D[u, x] + D[v, y]
            s2 = D[u, y] + D[v, x]
            if abs(s1 - s2) <= tol:      # uv|xy: the formula is only an upper bound, so it would bias upward
                continue
            est.append(max(s1, s2) - D[x, y])
    return est


def fourpoint_fill(D, fallback=None, tol_frac=0.05, max_witness=40, clip=True):
    """Fill every missing cell with the median four-point estimate. Returns (F, n_filled, n_fallback).

    fallback: matrix supplying a value where no witness quartet is usable (e.g. the triangle fill). Without it,
    those cells stay NaN. clip keeps estimates inside the triangle bounds implied by the observed entries.
    """
    F = D.copy()
    n_filled = n_fb = 0
    rng = np.random.default_rng(0)
    obs = np.where(np.isnan(D), np.inf, D)
    np.fill_diagonal(obs, np.inf)
    for u, v in zip(*np.where(np.triu(np.isnan(D), 1))):
        est = fourpoint_estimates(D, u, v, tol_frac, max_witness, rng)
        if est:
            val = float(np.median(est))
            if clip:
                lo = np.nanmax(np.abs(np.where(np.isinf(obs[u]), np.nan, obs[u]) -
                                      np.where(np.isinf(obs[v]), np.nan, obs[v])))
                hi = (obs[u] + obs[v]).min()
                if np.isfinite(lo):
                    val = max(val, float(lo))
                if np.isfinite(hi):
                    val = min(val, float(hi))
            F[u, v] = F[v, u] = max(val, 0.0)
            n_filled += 1
        elif fallback is not None:
            F[u, v] = F[v, u] = fallback[u, v]
            n_fb += 1
        else:
            n_fb += 1
    np.fill_diagonal(F, 0.0)
    return F, n_filled, n_fb


def _random_additive(n, seed):
    """Patristic distances of a random binary tree with random positive edge lengths.

    Clusters are joined at random. Each leaf carries its distance to its cluster's root, so joining clusters A
    and B with new edges a, b gives d(i, j) = (h[i] + a) + (h[j] + b) for i in A, j in B. That is a tree metric
    by construction, which is what the four-point condition needs.
    """
    rng = np.random.default_rng(seed)
    D = np.zeros((n, n))
    clusters = [[i] for i in range(n)]
    h = np.zeros(n)
    while len(clusters) > 1:
        i, j = rng.choice(len(clusters), 2, replace=False)
        A, B = clusters[i], clusters[j]
        a, b = rng.uniform(0.05, 0.6), rng.uniform(0.05, 0.6)
        for p in A:
            for q in B:
                D[p, q] = D[q, p] = (h[p] + a) + (h[q] + b)
        for p in A:
            h[p] += a
        for q in B:
            h[q] += b
        clusters = [c for k, c in enumerate(clusters) if k not in (i, j)] + [A + B]
    return D


def _self_test():
    ok = True
    for seed in range(5):
        D = _random_additive(16, seed)
        n = len(D)
        rng = np.random.default_rng(seed)
        iu, ju = np.triu_indices(n, 1)
        hit = rng.choice(len(iu), size=len(iu) // 5, replace=False)
        M = D.copy()
        M[iu[hit], ju[hit]] = M[ju[hit], iu[hit]] = np.nan
        F, filled, fb = fourpoint_fill(M, clip=False)
        err = np.abs(F[iu[hit], ju[hit]] - D[iu[hit], ju[hit]])
        err = err[~np.isnan(err)]
        worst = err.max() if len(err) else 0.0
        print(f"seed {seed}: {filled} filled, {fb} without a witness, max abs error {worst:.2e}")
        ok &= worst < 1e-9
    print("additive exactness:", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    _self_test()
