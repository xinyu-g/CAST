"""Summary of gtm_baseline.py (2026-11-18): mean nRF per condition and paired CIs of each GTM variant against CAST,
its guide tree and ASTRAL-III; error split into within- and between-group true edges (oracle groups).

  python gtm_summary.py  ->  results/full/gtm_summary.{json,md}
"""
import collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze import boot_ci

R = f"{os.path.dirname(os.path.abspath(__file__))}/results/full"
BASE = ["astral", "asteroid", "astrid_sp", "astrid_cal", "cast"]
GTM = ["gtm_oracle_astrid_sp", "gtm_oracle_astrid_cal", "gtm_centroid_astrid_sp", "gtm_centroid_astrid_cal"]
NAME = {"astral": "ASTRAL-III", "asteroid": "Asteroid -r 10", "astrid_sp": "ASTRID-SP", "astrid_cal": "ASTRID-Cal",
        "cast": "CAST", "gtm_oracle_astrid_sp": "GTM oracle / SP", "gtm_oracle_astrid_cal": "GTM oracle / Cal",
        "gtm_centroid_astrid_sp": "GTM centroid / SP", "gtm_centroid_astrid_cal": "GTM centroid / Cal"}
COND = ["c2", "c4", "c8", "r2", "r4", "r8"]


def ci(d):
    lo, hi = boot_ci(d)
    return {"mean": round(float(np.mean(d)), 4), "ci": [round(float(lo), 4), round(float(hi), 4)],
            "W": int(sum(x < 0 for x in d)), "T": int(sum(x == 0 for x in d)), "L": int(sum(x > 0 for x in d))}


def main():
    rows = [r for r in json.load(open(f"{R}/gtm_baseline.json")) if "score" in r]
    failed = [r for r in json.load(open(f"{R}/gtm_baseline.json")) if "score" not in r]
    cells = collections.defaultdict(list)
    for r in rows:
        for gt in (r["gt"], "all"):
            cells[(r["cond"], gt)].append(r)
    out, md = {"failed": failed}, ["# GTM baseline (gtm_baseline.py)\n",
                                   "Mean nRF; GTM − method paired over datasets with 95% bootstrap CI (2000 resamples, "
                                   "seed 0); negative = GTM more accurate. W/T/L = GTM better / tied / worse. "
                                   "within / between = fraction of true within- and between-group edges recovered "
                                   "(oracle groups).\n"]
    md += ["## Mean nRF (both gene-tree types, 40 datasets per condition)\n",
           "| cond | " + " | ".join(NAME[m] for m in BASE + GTM) + " |", "|---" * (1 + len(BASE + GTM)) + "|"]
    for c in COND:
        rs = cells[(c, "all")]
        md.append(f"| {c} | " + " | ".join(f"{np.mean([r['score'][m]['nRF'] for r in rs]):.3f}" for m in BASE + GTM) + " |")
    md += ["", "## Within / between edges recovered (both gene-tree types)\n",
           "| cond | " + " | ".join(NAME[m] for m in ["astral", "astrid_sp", "cast"] + GTM) + " |",
           "|---" * (1 + 3 + len(GTM)) + "|"]
    for c in COND:
        rs = cells[(c, "all")]
        def frac(m, k):
            a = sum(r["score"][m][k][0] for r in rs)
            b = sum(r["score"][m][k][1] for r in rs)
            return a / b if b else float("nan")
        md.append(f"| {c} | " + " | ".join(f"{frac(m, 'within'):.3f} / {frac(m, 'between'):.3f}"
                                           for m in ["astral", "astrid_sp", "cast"] + GTM) + " |")
    for key in sorted(cells, key=lambda k: (COND.index(k[0]), k[1])):
        rs = cells[key]
        res = {"n": len(rs), "mean": {m: round(float(np.mean([r["score"][m]["nRF"] for r in rs])), 4) for m in BASE + GTM},
               "unplaced": {g: sum(r.get(f"centroid_{g}_unplaced", 0) for r in rs) for g in ("astrid_sp", "astrid_cal")},
               "gtm_minus": {}}
        for g in GTM:
            guide = "astrid_sp" if g.endswith("_sp") else "astrid_cal"
            res["gtm_minus"][g] = {m: ci([r["score"][g]["nRF"] - r["score"][m]["nRF"] for r in rs])
                                   for m in ("cast", guide, "astral", "asteroid")}
        out["/".join(key)] = res
    md += ["", "## Paired differences (GTM − method), both gene-tree types\n",
           "| cond | GTM variant | − CAST | − guide | − ASTRAL-III | − Asteroid |", "|---|---|---|---|---|---|"]
    for c in COND:
        res = out[f"{c}/all"]
        for g in GTM:
            x = res["gtm_minus"][g]
            guide = "astrid_sp" if g.endswith("_sp") else "astrid_cal"
            f = lambda v: f"{v['mean']:+.3f} [{v['ci'][0]:+.3f}, {v['ci'][1]:+.3f}] {v['W']}/{v['T']}/{v['L']}"
            md.append(f"| {c} | {NAME[g]} | {f(x['cast'])} | {f(x[guide])} | {f(x['astral'])} | {f(x['asteroid'])} |")
    md += ["", "## By gene-tree type: GTM − CAST\n", "| cond | gt | " + " | ".join(NAME[g] for g in GTM) + " |",
           "|---" * (2 + len(GTM)) + "|"]
    for c in COND:
        for gt in ("est", "true"):
            x = out[f"{c}/{gt}"]["gtm_minus"]
            md.append(f"| {c} | {gt} | " + " | ".join(f"{x[g]['cast']['mean']:+.3f} [{x[g]['cast']['ci'][0]:+.3f}, "
                                                    f"{x[g]['cast']['ci'][1]:+.3f}]" for g in GTM) + " |")
    md += ["", "## Resolution and missed true splits (nFN), GTM − CAST on nFN (CAST trees are fully resolved)\n",
           "nRF counts a polytomy as no error and GTM's convex mode can leave polytomies, so nFN is the fairer measure.\n",
           "| cond | GTM variant | resolved | nFN | CAST nFN | GTM − CAST nFN |", "|---|---|---|---|---|---|"]
    for c in COND:
        rs = cells[(c, "all")]
        for g in GTM:
            d = ci([r["score"][g]["nFN"] - r["score"]["cast"]["nFN"] for r in rs])
            out[f"{c}/all"]["gtm_minus"][g]["cast_nFN"] = d
            md.append(f"| {c} | {NAME[g]} | {np.mean([r['score'][g]['resolved'] for r in rs]):.3f} | "
                      f"{np.mean([r['score'][g]['nFN'] for r in rs]):.3f} | {np.mean([r['score']['cast']['nFN'] for r in rs]):.3f} | "
                      f"{d['mean']:+.3f} [{d['ci'][0]:+.3f}, {d['ci'][1]:+.3f}] {d['W']}/{d['T']}/{d['L']} |")
    md += ["", "Centroid taxa ASTRAL could not place (single-taxon constraint trees), total per condition: " +
           ", ".join(f"{c} SP {out[c + '/all']['unplaced']['astrid_sp']} Cal {out[c + '/all']['unplaced']['astrid_cal']}"
                     for c in COND) + f". Failed datasets: {len(failed)}."]
    json.dump(out, open(f"{R}/gtm_summary.json", "w"), indent=1)
    open(f"{R}/gtm_summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
