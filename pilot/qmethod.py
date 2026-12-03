"""Quartet method on an (incomplete) ASTRID internode matrix, amalgamated with wQMC in Docker.

full quartets: all six entries observed; topology = smallest of the three sums,
weight = (second smallest - smallest) * (fewest gene trees behind any entry).
partial quartets: exactly one sum unobserved (all missing entries in that sum). If the two
observed sums differ by less than `tol`, the unobserved sum is taken to be the smallest;
otherwise the smaller observed sum wins. Weight = |gap - tol| * min count * `partial_weight`.
"""
import itertools, os, re, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WQMC_DIR = f"{HERE}/dl/wqmc_pack"
PAIRS = np.array([[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]])  # ab|cd, ac|bd, ad|bc

def all_quartets(n):
    return np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(n), 4)),
                       dtype=np.int16).reshape(-1, 4)

def quartets(D, N, partial=False, tol=1.0, partial_weight=0.5):
    """Return (Q, topo, w, stats); Q rows are taxon indices, topo indexes PAIRS."""
    Q = all_quartets(len(D))
    a, b, c, d = Q.T
    S = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    Nm = np.stack([N[a, b], N[c, d], N[a, c], N[b, d], N[a, d], N[b, c]], axis=1)
    Nm = np.where(Nm > 0, Nm, np.inf).min(axis=1)
    nmiss = np.isnan(S).sum(axis=1)
    topo = np.full(len(Q), -1)
    w = np.zeros(len(Q))
    full = nmiss == 0
    Sf = np.sort(S[full], axis=1)
    topo[full] = np.argmin(S[full], axis=1)
    w[full] = (Sf[:, 1] - Sf[:, 0]) * Nm[full]
    one = nmiss == 1
    if partial and one.any():
        Sp = S[one]
        missing = np.argmax(np.isnan(Sp), axis=1)
        filled = np.where(np.isnan(Sp), np.inf, Sp)
        known = np.sort(filled, axis=1)[:, :2]
        gap = known[:, 1] - known[:, 0]
        topo[one] = np.where(gap < tol, missing, np.argmin(filled, axis=1))
        w[one] = partial_weight * np.abs(gap - tol) * Nm[one]
    keep = (topo >= 0) & (w > 0)
    stats = {"full": int(full.sum()), "one_sum_missing": int(one.sum()), "written": int(keep.sum())}
    return Q[keep], topo[keep], w[keep], stats

def write_wqmc(path, Q, topo, w):
    """wQMC input: a,b|c,d:W with integer taxa, separated by spaces."""
    Qo = np.take_along_axis(Q, PAIRS[topo], axis=1)
    ws = w / w.max() * 1000
    with open(path, "w") as f:
        f.write(" ".join(f"{p},{q}|{r},{s}:{x:.6f}" for (p, q, r, s), x in zip(Qo, ws)))

def run_wqmc_batch(jobs, taxa):
    """jobs: {name: (Q, topo, w, out_tree_path)}. One container runs every job.

    Returns {name: seconds or None}. Output trees are written with taxon names.
    """
    empty = [name for name, (Q, _, _, _) in jobs.items() if len(Q) == 0]  # no usable quartets
    jobs = {name: j for name, j in jobs.items() if name not in empty}
    if not jobs:
        return {name: None for name in empty}
    tag = f"b{os.getpid()}_{int(time.time()*1000)}"
    script = []
    for name, (Q, topo, w, _) in jobs.items():
        write_wqmc(f"{WQMC_DIR}/{tag}_{name}.q", Q, topo, w)
        script.append(f"s=$(date +%s.%N); ./max-cut-tree qrtt={tag}_{name}.q weights=on otre={tag}_{name}.tre "
                      f">/dev/null 2>&1; e=$(date +%s.%N); awk -v s=$s -v e=$e 'BEGIN{{print \"{name}\", e-s}}'")
    r = subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{os.path.realpath(WQMC_DIR)}:/w", "-w", "/w",
                        "ubuntu:22.04", "bash", "-c", "; ".join(script)],
                       capture_output=True, text=True)
    secs = {}
    for line in r.stdout.strip().split("\n"):
        if line.strip():
            k, v = line.split()
            secs[k] = float(v)
    out = {}
    for name, (_, _, _, dest) in jobs.items():
        q, t = f"{WQMC_DIR}/{tag}_{name}.q", f"{WQMC_DIR}/{tag}_{name}.tre"
        if os.path.exists(t) and os.path.getsize(t) > 0:
            txt = re.sub(r"(?<=[(,])(\d+)(?=[),])", lambda m: taxa[int(m.group(1))], open(t).read())
            open(dest, "w").write(txt)
            out[name] = secs.get(name)
            os.remove(t)
        else:
            out[name] = None
        os.remove(q)
    out.update({name: None for name in empty})
    return out
