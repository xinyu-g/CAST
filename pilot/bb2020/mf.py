"""B&B 2020 matrix factorization imputer: external/ImputeDistances/MatrixFactorization.py (commit 0a5f5d4)
compiled with numba, keeping the original's update order.

As in the original: R holds the lower triangle only (upper triangle 0, diagonal 0, missing -1); K = n;
P, Q ~ U[0, 1); SGD over cells with i >= j and R >= 0, updating P[i][k] then Q[k][j] (with the new P[i][k]);
alpha = 0.002, beta = 0.02; up to 10,000 sweeps, stopping when the regularized error over R > 0 is < 1e-6;
missing (i, j) with i > j filled with P[i] . Q[j]. The output is symmetrized from the lower triangle and not
clamped (the original writes only the lower triangle).

Usage: python mf.py in.npy out.npy [seed] [steps]
"""
import sys, time
import numpy as np
from numba import njit

@njit
def _dot(P, Q, i, j, K):
    s = 0.0
    for k in range(K):
        s += P[i, k] * Q[k, j]
    return s

@njit
def _factorize(R, P, Q, K, steps, alpha, beta):
    Q = Q.T.copy()
    n, m = R.shape
    e = 0.0
    for step in range(steps):
        for i in range(n):
            for j in range(m):
                if R[i, j] >= 0 and i >= j:
                    eij = R[i, j] - _dot(P, Q, i, j, K)
                    for k in range(K):
                        P[i, k] = P[i, k] + alpha * (2 * eij * Q[k, j] - beta * P[i, k])
                        Q[k, j] = Q[k, j] + alpha * (2 * eij * P[i, k] - beta * Q[k, j])
        e = 0.0
        for i in range(n):
            for j in range(m):
                if R[i, j] > 0:
                    d = R[i, j] - _dot(P, Q, i, j, K)
                    e += d * d
                    for k in range(K):
                        e += (beta / 2) * (P[i, k] ** 2 + Q[k, j] ** 2)
        if e < 0.000001:
            break
    return P, Q.T.copy(), step + 1, e

def original_R(D):
    """The matrix the original parser builds from a lower-triangular .dis file."""
    n = len(D)
    R = np.zeros((n, n))
    il = np.tril_indices(n, -1)
    R[il] = np.where(np.isnan(D[il]), -1.0, D[il])
    return R

def impute(D, seed=0, steps=10000, alpha=0.002, beta=0.02, P=None, Q=None):
    R = original_R(np.asarray(D, dtype=np.float64))
    n = len(R)
    rng = np.random.RandomState(seed)
    if P is None:
        P, Q = rng.rand(n, n), rng.rand(n, n)
    nP, nQ, ran, e = _factorize(R, P.copy(), Q.copy(), n, steps, alpha, beta)
    nR = nP @ nQ.T
    out = np.array(D, dtype=np.float64)
    il = np.tril_indices(n, -1)
    lo = np.zeros((n, n)); lo[il] = nR[il]
    full = lo + lo.T
    miss = np.isnan(out)
    out[miss] = full[miss]
    return out, ran, e

if __name__ == "__main__":
    D = np.load(sys.argv[1])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    steps = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
    t0 = time.time()
    out, ran, e = impute(D, seed=seed, steps=steps)
    np.save(sys.argv[2], out)
    print("MF_DONE steps", ran, "error", e, "seconds", round(time.time() - t0, 1))
