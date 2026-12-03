"""Choose between CAST's tree and the study-refined tree by score (2026-11-19).

For every dataset of the given modes (c, r, ov, ovn; trees from gtm_studies.py and refine_rescore.py): the Asteroid
score of both trees (the "Starting score" Asteroid prints when started from the tree; higher is better, one decimal)
and the ASTRAL-III quartet score of both (astral -q; the raw count, higher is better). Rules: always refined; refined
when its Asteroid score is strictly higher; refined when its quartet score is strictly higher. Reports the nFN of each
rule against CAST, and how often each score prefers the more accurate tree when the two trees differ in nFN.

  python refine_select.py [workers] [modes, default c,r,ov,ovn]  ->  results/full/refine_select.{json,md}
"""
import json, os, re, subprocess, sys
from multiprocessing import Pool
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
MODES = sys.argv[2].split(",") if len(sys.argv) > 2 and sys.argv[1].isdigit() else ["c", "r", "ov", "ovn"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtm_baseline as gb  # sets sys.argv for njm/onekp
import numpy as np
import gtm_followup as gf
import gtm_studies as gs
import study_refine as sr
from analyze import boot_ci

HERE = gb.HERE
R = f"{HERE}/results/full"
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def asteroid_score(genes, tree, prefix):
    r = subprocess.run([ASTEROID, "-i", genes, "-p", prefix, "-t", tree], capture_output=True, text=True)
    return float(re.search(r"Starting score: (\S+)", r.stdout).group(1))


def quartet_score(genes, tree, prefix):
    r = subprocess.run(["java", "-Xmx8g", "-jar", sr.ASTRAL_JAR, "-q", tree, "-i", genes, "-o", f"{prefix}.tre"],
                       capture_output=True, text=True)
    return int(re.search(r"Final quartet score is: (\d+)", r.stderr).group(1))


def job(j):
    mode, ils, rep, kind, cond, f = j
    d = gs.data_dir(mode, ils, rep, kind, cond, f)
    cast = f"{d}/m.cast.tre" if mode in ("ov", "ovn") else gb.existing(d, "njm" if mode == "c" else "njm_rand")["cast"]
    refined = f"{d}/gtm/studies/gtm_core_cast.resolved.tre"
    genes, sfile = f"{d}/genes.tre", f"{d}/species.tre"
    taxa = sorted(l.taxon.label for l in gf.utree(sfile).leaf_node_iter())
    sd = f"{d}/gtm/studies/select"
    os.makedirs(sd, exist_ok=True)
    row = {"mode": mode, "ils": ils, "rep": rep, "gt": kind, "cond": cond, "f": f}
    for k, t in (("cast", cast), ("refined", refined)):
        row[k] = {"nFN": gf.score(t, sfile, taxa)["nFN"], "asteroid": asteroid_score(genes, t, f"{sd}/{k}.ast"),
                  "quartet": quartet_score(genes, t, f"{sd}/{k}.q")}
    return row


def summarize(rows):
    md = ["# Choosing between CAST and the study-refined tree by score (refine_select.py)\n",
          "Mean nFN over 40 datasets per row; rule − CAST paired with 95% bootstrap CI and W/T/L (better / tied / "
          "worse). A rule takes the refined tree when its score is strictly higher. \"prefers the more accurate\": "
          "among datasets where the two trees differ in nFN, how often the score is higher for the tree with lower "
          "nFN (ties in score count as wrong).\n",
          "| cond | CAST | always refined − CAST | Asteroid rule − CAST | quartet rule − CAST | refined chosen (Asteroid / quartet) | "
          "trees differ in nFN | Asteroid prefers the more accurate | quartet prefers the more accurate |",
          "|---" * 9 + "|"]
    keys = []
    for r in rows:
        if (r["mode"], r["cond"], r["f"]) not in keys:
            keys.append((r["mode"], r["cond"], r["f"]))
    out = {}
    for mode, cond, f in keys:
        rs = [r for r in rows if (r["mode"], r["cond"], r["f"]) == (mode, cond, f)]
        cast = np.array([r["cast"]["nFN"] for r in rs])
        ref = np.array([r["refined"]["nFN"] for r in rs])
        pick = {s: np.array([r["refined"][s] > r["cast"][s] for r in rs]) for s in ("asteroid", "quartet")}

        def dif(x):
            d = x - cast
            lo, hi = boot_ci(d)
            return f"{d.mean():+.3f} [{lo:+.3f}, {hi:+.3f}] {(d < 0).sum()}/{(d == 0).sum()}/{(d > 0).sum()}"
        differ = [r for r in rs if r["refined"]["nFN"] != r["cast"]["nFN"]]

        def agree(s):
            good = sum((r["refined"][s] > r["cast"][s]) if r["refined"]["nFN"] < r["cast"]["nFN"]
                       else (r["cast"][s] > r["refined"][s]) for r in differ)
            return f"{good}/{len(differ)}"
        name = f"{mode}: {cond}" + ("" if f is None else f" f={f}")
        md.append(f"| {name} | {cast.mean():.3f} | {dif(ref)} | {dif(np.where(pick['asteroid'], ref, cast))} | "
                  f"{dif(np.where(pick['quartet'], ref, cast))} | {pick['asteroid'].sum()} / {pick['quartet'].sum()} | "
                  f"{len(differ)} | {agree('asteroid')} | {agree('quartet')} |")
        out[name] = {"n": len(rs), "differ": len(differ), "agree_asteroid": agree("asteroid"),
                     "agree_quartet": agree("quartet")}
    return md, out


def main():
    jobs = [j for m in MODES for j in gs.jobs(m)]
    with Pool(WORKERS) as pool:
        rows = pool.map(job, jobs, chunksize=2)
    md, _ = summarize(rows)
    json.dump(rows, open(f"{R}/refine_select.json", "w"), indent=1)
    open(f"{R}/refine_select.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
