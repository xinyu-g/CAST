"""A blending disjoint tree merger along the taxon-moving sweep (2026-11-19).

GTM cannot interleave its subsets, so moving taxa between the oracle groups (gtm_followup.py sweep, p = fraction of
taxa moved) makes its subsets non-convex and its output worse. Constrained-INC (Zhang, Rao & Warnow 2018;
external/constraint_inc at b814168, built from source) adds taxa one by one in Prim order of an MST of a distance
matrix, keeps every constraint tree, and places each taxon by quartet votes, so subsets can interleave. Run with the
same constraint trees as the sweep (estimated = ASTRAL-III per part, true = true tree restricted to each part; parts
with < 3 taxa, non-binary constraint trees (stars written for parts whose taxa share no gene; Constrained-INC
rejects them) and taxa ASTRAL could not place are left to Constrained-INC, which places taxa outside every constraint
tree) and the shortest-path filled matrix (v2.spfill.csv, ASTRID-SP's input):
  cinc_fpm      quartets from the matrix (four-point method)
  cinc_cast     quartets from CAST's tree (-q subtree -g CAST)
Compared with GTM (CAST guide) from results/full/gtm_sweep.json on the same parts.

Constrained-INC calls check_binary.py, remove_internal_labels.py and tree_to_dist.py from its tools/ folder through
the wrappers in bin_cinc/ (they only read and write trees with DendroPy), and writes a file "tmp" in its working
directory, so each run gets its own directory.

  python cinc_sweep.py [workers]  ->  results/full/cinc_sweep.{json,md}
"""
import json, os, shutil, subprocess, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import njm
from analyze import boot_ci

HERE = gb.HERE
R = f"{HERE}/results/full"
CINC = os.path.realpath(f"{HERE}/../external/constraint_inc/constraint_inc")
ENV = dict(os.environ, PATH=f"{HERE}/bin_cinc:" + os.environ["PATH"])


def phylip(csv, out):
    lines = open(csv).read().split("\n")
    names = lines[0].split(",")[1:]
    rows = [l.split(",") for l in lines[1:] if l.strip()]
    with open(out, "w") as f:
        f.write(f"{len(names)}\n")
        for r in rows:
            f.write(r[0] + " " + " ".join(r[1:]) + "\n")


def leaves(path):
    return [l.taxon.label for l in gf.utree(path).leaf_node_iter()]


def binary(path):
    """Constrained-INC accepts only binary constraint trees (tools/check_binary.py)."""
    t = gf.utree(path)
    return all(len(n.adjacent_nodes()) in (1, 3) for n in t.preorder_node_iter())


def cinc(wd, mat, ctrees, out, guide=None):
    os.makedirs(wd, exist_ok=True)
    cts = []
    for i, c in enumerate(ctrees):
        cts.append(f"{wd}/c{i}.tre")
        shutil.copy(c, cts[-1])
    q = ["-q", "subtree", "-g", guide] if guide else ["-q", "fpm"]
    r = subprocess.run([CINC, "-i", mat, "-o", out, *q, "-t", *cts], cwd=wd, env=ENV, capture_output=True, text=True)
    ok = r.returncode == 0 and os.path.exists(out) and os.path.getsize(out) > 0 and "failed" not in r.stdout
    return out if ok else None


def job(j):
    ils, rep, kind, cond = j
    d = gf.run_dir(cond, ils, rep, kind)
    st, _, taxa = njm.load(ils, rep, kind)
    groups = gb.oracle_groups(st, cond, ils, rep, kind)
    sfile, sd = f"{d}/species.tre", f"{d}/gtm/sweep"
    cd = f"{sd}/cinc"
    os.makedirs(cd, exist_ok=True)
    mat = f"{cd}/spfill.phy"
    phylip(f"{d}/v2.spfill.csv", mat)
    cast = gb.existing(d, "njm")["cast"]
    guide = f"{cd}/cast_guide.tre"
    open(guide, "w").write(open(cast).read().strip() + "\n")
    row = {"ils": ils, "rep": rep, "gt": kind, "cond": cond, "p": {}}
    for p in gf.P_SWEEP:
        r = {}
        for ck, pat in (("est", "p{p}_{i}.tre"), ("true", "p{p}_true{i}.tre")):
            cts, dropped = [], 0
            for i in range(len(groups)):
                f = f"{sd}/{pat.format(p=p, i=i)}"
                if os.path.exists(f) and len(leaves(f)) >= 3:
                    if binary(f):
                        cts.append(f)
                    else:  # a star (a part whose taxa share no gene) or other polytomy: no usable constraint
                        dropped += 1
            r[f"{ck}_dropped_nonbinary"] = dropped
            for name, g in (("fpm", None), ("cast", guide)):
                out = cinc(f"{cd}/p{p}_{ck}_{name}", mat, cts, f"{cd}/p{p}_{ck}_{name}.tre", g)
                r[f"{ck}_ct/cinc_{name}"] = gf.score(out, sfile, taxa, groups) if out else "FAIL"
            r[f"{ck}_constraint_trees"] = len(cts)
        row["p"][str(p)] = r
    print(json.dumps({"run": os.path.basename(d), "nFN": {p: {k: (v if v == "FAIL" else round(v["nFN"], 3))
                      for k, v in x.items() if "/" in k} for p, x in row["p"].items()}}), flush=True)
    return row


def main():
    rows = [r for r in json.load(open(f"{R}/gtm_sweep.json"))["rows"] if "error" not in r]
    jobs = [(r["ils"], r["rep"], r["gt"], r["cond"]) for r in rows]
    with Pool(WORKERS) as pool:
        out = pool.map(job, jobs, chunksize=1)
    json.dump(out, open(f"{R}/cinc_sweep.json", "w"), indent=1)
    gtm = {(r["ils"], r["rep"], r["gt"], r["cond"]): r for r in rows}
    md = ["# Constrained-INC (blending) against GTM along the taxon-moving sweep (cinc_sweep.py)\n",
          "Mean nFN over 40 datasets per row; p = fraction of taxa moved between oracle groups (p = 1: random groups). "
          "Constraint trees as in gtm_followup.py sweep (est = per-part ASTRAL-III, true = true tree restricted). "
          "CINC fpm = quartets from the SP-filled matrix; CINC CAST = quartets from CAST's tree. Last columns: paired "
          "CINC CAST − GTM (CAST guide) with 95% bootstrap CI and W/T/L.\n",
          "| cond | p | CAST alone | GTM est / CAST | CINC est / fpm | CINC est / CAST | GTM true / CAST | CINC true / fpm | "
          "CINC true / CAST | CINC − GTM, est | CINC − GTM, true | fails (CINC) | non-binary dropped (est) |", "|---" * 13 + "|"]
    for c in ("c4", "c8"):
        rs = [r for r in out if r["cond"] == c]
        for p in map(str, gf.P_SWEEP):
            g = lambda r, k: gtm[(r["ils"], r["rep"], r["gt"], r["cond"])]["p"][p]["score"][k]
            ok = [r for r in rs if all(isinstance(r["p"][p][k], dict) for k in r["p"][p] if "/" in k)]
            fails = len(rs) - len(ok)
            mean = lambda f: np.mean([f(r)["nFN"] for r in ok])

            def dif(ck):
                x = np.array([r["p"][p][f"{ck}_ct/cinc_cast"]["nFN"] - g(r, f"{ck}_ct/cast")["nFN"] for r in ok])
                lo, hi = boot_ci(x)
                return f"{x.mean():+.3f} [{lo:+.3f}, {hi:+.3f}] {(x < 0).sum()}/{(x == 0).sum()}/{(x > 0).sum()}"
            cast_alone = np.mean([gtm[(r["ils"], r["rep"], r["gt"], r["cond"])]["score"]["cast"]["nFN"] for r in ok])
            md.append(f"| {c} | {p} | {cast_alone:.3f} | {mean(lambda r: g(r, 'est_ct/cast')):.3f} | "
                      f"{mean(lambda r: r['p'][p]['est_ct/cinc_fpm']):.3f} | {mean(lambda r: r['p'][p]['est_ct/cinc_cast']):.3f} | "
                      f"{mean(lambda r: g(r, 'true_ct/cast')):.3f} | {mean(lambda r: r['p'][p]['true_ct/cinc_fpm']):.3f} | "
                      f"{mean(lambda r: r['p'][p]['true_ct/cinc_cast']):.3f} | {dif('est')} | {dif('true')} | {fails} | "
                      f"{sum(r['p'][p]['est_dropped_nonbinary'] for r in rs)} |")
    open(f"{R}/cinc_sweep.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
