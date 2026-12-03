"""Step 3: tune the partial-quartet variant on the dev replicates (1-3) only.

For every dev dataset with missing entries, compare the full-only quartet method with the
partial variant over a grid of tie tolerances and partial-quartet weights. Writes
results/tune_partial.json and prints mean nRF per setting.
"""
import glob, itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qmethod as qm, test_bridge as tb, grid

HERE = os.path.dirname(os.path.abspath(__file__))
TOLS, PWS = (0.5, 1.0, 2.0), (0.25, 0.5, 1.0)  # round 1
if len(sys.argv) > 2:  # e.g. python tune_partial.py 0,0.25,0.5 1,2 round2
    TOLS = tuple(float(x) for x in sys.argv[1].split(","))
    PWS = tuple(float(x) for x in sys.argv[2].split(","))
TAG = sys.argv[3] if len(sys.argv) > 3 else ""

def base_arrays(D, N):
    Q = qm.all_quartets(len(D))
    a, b, c, d = Q.T
    S = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    Nm = np.stack([N[a, b], N[c, d], N[a, c], N[b, d], N[a, d], N[b, c]], axis=1)
    Nm = np.where(Nm > 0, Nm, np.inf).min(axis=1)
    nmiss = np.isnan(S).sum(axis=1)
    full, one = nmiss == 0, nmiss == 1
    Sf = np.sort(S[full], axis=1)
    fq = (Q[full], np.argmin(S[full], axis=1), (Sf[:, 1] - Sf[:, 0]) * Nm[full])
    Sp = S[one]
    filled = np.where(np.isnan(Sp), np.inf, Sp)
    known = np.sort(filled, axis=1)[:, :2]
    pq = (Q[one], np.argmax(np.isnan(Sp), axis=1), np.argmin(filled, axis=1), known[:, 1] - known[:, 0], Nm[one])
    return fq, pq

def variant(fq, pq, tol, pw):
    Qp, missing, smaller, gap, nm = pq
    topo = np.where(gap < tol, missing, smaller)
    w = pw * np.abs(gap - tol) * nm
    Q = np.concatenate([fq[0], Qp]); t = np.concatenate([fq[1], topo]); W = np.concatenate([fq[2], w])
    keep = W > 0
    return Q[keep], t[keep], W[keep]

def main():
    rows = []
    for path in sorted(glob.glob(f"{HERE}/results/grid/*.json")):
        r = json.load(open(path))
        if r["rep"] > 3 or r["cond"] == "uniform40":
            continue
        pre = f"{HERE}/data/{r['ils']}_{r['rep']}/{r['cond']}/{r['gt']}"
        m = np.load(f"{pre}.matrix.npz")
        D, N, taxa = m["D"], m["N"], [str(t) for t in m["taxa"]]
        fq, pq = base_arrays(D, N)
        tmp = f"{HERE}/data/tune_tmp"; os.makedirs(tmp, exist_ok=True)
        for f in glob.glob(f"{tmp}/*.tre"):  # never score a tree left over from another dataset
            os.remove(f)
        jobs = {"full": (*fq, f"{tmp}/full.tre")}
        for tol, pw in itertools.product(TOLS, PWS):
            jobs[f"t{tol}_w{pw}"] = (*variant(fq, pq, tol, pw), f"{tmp}/t{tol}_w{pw}.tre")
        qm.run_wqmc_batch(jobs, taxa)
        sfile = grid.species_tree_file(r["ils"], r["rep"])
        score = {k: tb.score(sfile, j[3])["nRF"] for k, j in jobs.items() if os.path.exists(j[3])}
        row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")} | {"n_partial": int(len(pq[0])), "nRF": score}
        rows.append(row); print(json.dumps(row), flush=True)
    json.dump(rows, open(f"{HERE}/results/tune_partial{TAG and '_' + TAG}.json", "w"), indent=1)
    keys = rows[0]["nRF"].keys()
    print("\nmean nRF over", len(rows), "dev datasets with missing entries")
    for k in sorted(keys, key=lambda k: np.mean([r["nRF"][k] for r in rows])):
        diffs = [r["nRF"][k] - r["nRF"]["full"] for r in rows]
        print(f"  {k:12s} {np.mean([r['nRF'][k] for r in rows]):.4f}   vs full: mean diff {np.mean(diffs):+.4f}, "
              f"better in {sum(d < 0 for d in diffs)}, worse in {sum(d > 0 for d in diffs)}")

if __name__ == "__main__":
    main()
