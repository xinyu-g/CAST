"""Rescore the core-variant GTM trees of gtm_studies.py after resolving their polytomies with CAST's tree (2026-11-18).

For every dataset of modes c, r, ov and ovn: study_refine.resolve_with(gtm_core_cast.tre, CAST's tree) and score the
result. Reports nFN and nRF of CAST, the core GTM tree and the resolved tree, with paired CIs against CAST.

  python refine_rescore.py [workers]  ->  results/full/refine_rescore.{json,md}
"""
import json, os, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import gtm_studies as gs
import study_refine as sr
from analyze import boot_ci

R = f"{gb.HERE}/results/full"


def job(j):
    mode, ils, rep, kind, cond, f = j
    d = gs.data_dir(mode, ils, rep, kind, cond, f)
    if mode in ("ov", "ovn"):
        cast = f"{d}/m.cast.tre"
    else:
        cast = gb.existing(d, "njm" if mode == "c" else "njm_rand")["cast"]
    sfile = f"{d}/species.tre"
    taxa = sorted(l.taxon.label for l in gf.utree(sfile).leaf_node_iter())
    core = f"{d}/gtm/studies/gtm_core_cast.tre"
    out, before, mid, after = sr.resolve_with(core, cast, f"{d}/gtm/studies/gtm_core_cast.resolved.tre")
    row = {"mode": mode, "ils": ils, "rep": rep, "gt": kind, "cond": cond, "f": f, "score": {},
           "resolved_passes": [before, mid, after]}
    for k, p in (("cast", cast), ("core", core), ("resolved", out)):
        s = gf.score(p, sfile, taxa)
        row["score"][k] = {m: s[m] for m in ("nFN", "nRF", "resolved")}
    return row


def main():
    jobs = [j for m in ("c", "r", "ov", "ovn") for j in gs.jobs(m)]
    with Pool(WORKERS) as pool:
        rows = pool.map(job, jobs, chunksize=4)
    json.dump(rows, open(f"{R}/refine_rescore.json", "w"), indent=1)
    md = ["# Core variant with polytomies resolved by CAST's tree (refine_rescore.py)\n",
          "Mean over 40 datasets per row; differences against CAST paired, 95% bootstrap CI, W/T/L (better / tied / "
          "worse). core = GTM output of gtm_studies.py; resolved = core with polytomies resolved by CAST's tree "
          "(compatible splits, then CAST restricted to one representative per branch; the output of cast.py --studies).\n",
          "| cond | CAST nFN | core nFN | resolved nFN | resolved − CAST nFN | core resolved | after pass 1 | after pass 2 | resolved − CAST nRF |",
          "|---|---|---|---|---|---|---|---|---|"]
    keys = []
    for r in rows:
        k = (r["mode"], r["cond"], r["f"])
        if k not in keys:
            keys.append(k)
    for mode, cond, f in keys:
        rs = [r for r in rows if (r["mode"], r["cond"], r["f"]) == (mode, cond, f)]
        v = lambda a, m: np.array([r["score"][a][m] for r in rs])

        def dif(m):
            x = v("resolved", m) - v("cast", m)
            lo, hi = boot_ci(x)
            return f"{x.mean():+.3f} [{lo:+.3f}, {hi:+.3f}] {(x < 0).sum()}/{(x == 0).sum()}/{(x > 0).sum()}"
        name = cond if f is None else f"{cond} f={f}"
        md.append(f"| {name} | {v('cast', 'nFN').mean():.3f} | {v('core', 'nFN').mean():.3f} | "
                  f"{v('resolved', 'nFN').mean():.3f} | {dif('nFN')} | "
                  f"{v('core', 'resolved').mean():.3f} | {np.mean([r['resolved_passes'][1] for r in rs]):.3f} | "
                  f"{np.mean([r['resolved_passes'][2] for r in rs]):.3f} | {dif('nRF')} |")
    open(f"{R}/refine_rescore.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
