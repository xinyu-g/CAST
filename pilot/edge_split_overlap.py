"""Within- and between-group error of CAST, ASTRAL-III and the study-refined tree under study overlap (2026-11-19).

Why does ASTRAL-III catch up with CAST when studies share taxa from neighbouring clades (gtm_studies_overlap_near.md)?
For c4 and c8 with no overlap (data/full/njm), uniform overlap (njm_ov) and overlap from neighbouring clades (njm_ovn):
the fraction of true within-group and between-group edges (oracle groups, metrics.edge_types via gtm_followup.score)
recovered by CAST, ASTRAL-III and the refined tree (gtm_core_cast.resolved.tre), and paired differences in missed
within- and between-group edges per dataset (as a fraction of all n - 3 true edges, so the two parts add up to nFN).

  python edge_split_overlap.py [workers]  ->  results/full/edge_split_overlap.{json,md}
"""
import json, os, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import gtm_studies as gs
import njm
from analyze import boot_ci

R = f"{gb.HERE}/results/full"


def jobs():
    base = [(ils, rep, kind) for ils in ("10M", "500K") for rep in range(1, 11) for kind in ("est", "true")]
    out = [("c", *b, cond, None) for cond in ("c4", "c8") for b in base]
    return out + [(m, *b, cond, f) for m in ("ov", "ovn") for cond in ("c4", "c8") for f in gs.F_OV for b in base]


def job(j):
    mode, ils, rep, kind, cond, f = j
    d = gs.data_dir(mode, ils, rep, kind, cond, f)
    cast = f"{d}/m.cast.tre" if mode != "c" else gb.existing(d, "njm")["cast"]
    trees = {"cast": cast, "astral": f"{d}/m.astral.tre", "refined": f"{d}/gtm/studies/gtm_core_cast.resolved.tre"}
    st, _, taxa = njm.load(ils, rep, kind)
    groups = gb.oracle_groups(st, cond, ils, rep, kind)
    row = {"mode": mode, "ils": ils, "rep": rep, "gt": kind, "cond": cond, "f": f, "score": {}}
    for k, t in trees.items():
        s = gf.score(t, f"{d}/species.tre", taxa, groups)
        row["score"][k] = {m: s[m] for m in ("nFN", "within", "between")}
    return row


def main():
    with Pool(WORKERS) as pool:
        rows = pool.map(job, jobs(), chunksize=4)
    json.dump(rows, open(f"{R}/edge_split_overlap.json", "w"), indent=1)
    md = ["# Within- and between-group error under study overlap (edge_split_overlap.py)\n",
          "Recovered = fraction of true within- / between-group edges (oracle groups) found, pooled over 40 datasets. "
          "Missed differences are per dataset, as a fraction of all true edges (within + between = nFN difference), "
          "mean with 95% bootstrap CI; negative = first method misses fewer.\n",
          "| design | cond | within edges | between edges | within recovered (CAST / ASTRAL-III / refined) | "
          "between recovered (CAST / ASTRAL-III / refined) | ASTRAL − CAST missed within | ASTRAL − CAST missed between | "
          "refined − CAST missed within | refined − CAST missed between |", "|---" * 10 + "|"]
    keys = []
    for r in rows:
        if (r["mode"], r["cond"], r["f"]) not in keys:
            keys.append((r["mode"], r["cond"], r["f"]))
    name = {"c": "no overlap", "ov": "uniform", "ovn": "neighbouring"}
    for mode, cond, f in sorted(keys, key=lambda k: (k[1], ["c", "ov", "ovn"].index(k[0]), k[2] or 0)):
        rs = [r for r in rows if (r["mode"], r["cond"], r["f"]) == (mode, cond, f)]
        rec = lambda m, part: sum(r["score"][m][part][0] for r in rs) / sum(r["score"][m][part][1] for r in rs)
        tot = lambda r: r["score"]["cast"]["within"][1] + r["score"]["cast"]["between"][1]
        miss = lambda r, m, part: (r["score"][m][part][1] - r["score"][m][part][0]) / tot(r)

        def dif(m, part):
            x = np.array([miss(r, m, part) - miss(r, "cast", part) for r in rs])
            lo, hi = boot_ci(x)
            return f"{x.mean():+.3f} [{lo:+.3f}, {hi:+.3f}]"
        md.append(f"| {name[mode]}{'' if f is None else f' f={f}'} | {cond} | "
                  f"{np.mean([r['score']['cast']['within'][1] for r in rs]):.1f} | "
                  f"{np.mean([r['score']['cast']['between'][1] for r in rs]):.1f} | " +
                  " / ".join(f"{rec(m, 'within'):.3f}" for m in ("cast", "astral", "refined")) + " | " +
                  " / ".join(f"{rec(m, 'between'):.3f}" for m in ("cast", "astral", "refined")) + " | " +
                  f"{dif('astral', 'within')} | {dif('astral', 'between')} | {dif('refined', 'within')} | "
                  f"{dif('refined', 'between')} |")
    open(f"{R}/edge_split_overlap.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
