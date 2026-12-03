"""Tables for gtm_followup.py (2026-11-18).  python gtm_followup_summary.py  ->  results/full/gtm_followup.md"""
import collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze import boot_ci

R = f"{os.path.dirname(os.path.abspath(__file__))}/results/full"
md = ["# GTM follow-ups (gtm_followup.py)\n",
      "nFN = fraction of true splits missed (GTM's convex mode can leave polytomies, which nRF under-penalises). "
      "Paired differences are means over datasets with 95% bootstrap CI (2000 resamples, seed 0). "
      "40 datasets per condition (2 heights x 10 reps x 2 gene-tree types).\n"]


def load(mode):
    p = f"{R}/gtm_{mode}.json"
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    bad = [r for r in d["rows"] if "error" in r]
    if bad:
        md.append(f"**{mode}: {len(bad)} failed jobs:** " + ", ".join(str(r["job"]) for r in bad) + "\n")
    return d | {"rows": [r for r in d["rows"] if "error" not in r]}


def ci(d):
    lo, hi = boot_ci(d)
    return f"{np.mean(d):+.3f} [{lo:+.3f}, {hi:+.3f}]"


def v(s, k="nFN"):
    return s[k] if isinstance(s, dict) else None


def grid():
    d = load("grid")
    if not d:
        return
    md.append("## Oracle grid and better guide (c2, c4, c8)\n")
    md.append("Mean nFN; rows = constraint trees (estimated oracle-group ASTRAL trees with outgroups pruned, or the "
              "true species tree restricted to each group); columns = guide. Last column: GTM − CAST nFN with the "
              "CAST guide and estimated constraint trees.\n")
    md.append("| cond | constraint trees | ASTRID-SP | ASTRID-Cal | CAST | true tree | resolved (CAST guide) | GTM(est, CAST guide) − CAST |")
    md.append("|---|---|---|---|---|---|---|---|")
    for c in ("c2", "c4", "c8"):
        rs = [r for r in d["rows"] if r["cond"] == c]
        for ck in ("est", "true"):
            cells = [np.mean([v(r["score"][f"{ck}_ct/{g}"]) for r in rs]) for g in ("astrid_sp", "astrid_cal", "cast", "true")]
            res = np.mean([v(r["score"][f"{ck}_ct/cast"], "resolved") for r in rs])
            last = ci([v(r["score"]["est_ct/cast"]) - v(r["score"]["cast"]) for r in rs]) if ck == "est" else ""
            md.append(f"| {c} | {ck} | " + " | ".join(f"{x:.3f}" for x in cells) + f" | {res:.3f} | {last} |")
        base = {m: np.mean([v(r["score"][m]) for r in rs]) for m in ("astral", "astrid_sp", "astrid_cal", "cast")}
        md.append(f"| {c} | (methods alone) | {base['astrid_sp']:.3f} | {base['astrid_cal']:.3f} | {base['cast']:.3f} | 0 | | "
                  f"ASTRAL-III {base['astral']:.3f} |")
    md.append("")
    md.append("Between-group true edges recovered (fraction), estimated constraint trees:\n")
    md.append("| cond | ASTRID-SP guide | ASTRID-Cal guide | CAST guide | true guide | CAST alone |")
    md.append("|---|---|---|---|---|---|")
    for c in ("c2", "c4", "c8"):
        rs = [r for r in d["rows"] if r["cond"] == c]
        f = lambda m: sum(r["score"][m]["between"][0] for r in rs) / max(1, sum(r["score"][m]["between"][1] for r in rs))
        md.append(f"| {c} | " + " | ".join(f"{f('est_ct/' + g):.3f}" for g in ("astrid_sp", "astrid_cal", "cast", "true"))
                  + f" | {f('cast'):.3f} |")
    md.append("")


def convexity():
    d = load("convexity")
    if not d:
        return
    md.append("## Convexity of centroid subsets in the true species tree\n")
    md.append("Per condition and starting tree: mean nRF of the start; for subsets of <= 20 taxa, <= 25 taxa and as many "
              "subsets as oracle groups (k): % of subsets not convex / % that are clades / mean taxa to remove "
              "(greedy upper bound) for a convex partition.\n")
    md.append("| cond | start | nRF | cap 20 | cap 25 | k = groups | oracle groups |")
    md.append("|---|---|---|---|---|---|---|")
    fmt = lambda xs: (f"{100 * sum(x['not_convex'] for x in xs) / sum(x['subsets'] for x in xs):.0f}% / "
                      f"{100 * sum(x['clades'] for x in xs) / sum(x['subsets'] for x in xs):.0f}% / "
                      f"{np.mean([x['taxa_to_remove'] for x in xs]):.1f}")
    for c in ("c2", "c4", "c8", "r2", "r4", "r8"):
        rs = [r for r in d["rows"] if r["cond"] == c]
        for s in ("astrid_sp", "astrid_cal", "njs"):
            xs = [r["starts"][s] for r in rs if s in r["starts"]]
            md.append(f"| {c} | {s} (n={len(xs)}) | {np.mean([x['nRF'] for x in xs]):.3f} | " +
                      " | ".join(fmt([x[k] for x in xs]) for k in ("cap20", "cap25", "k")) +
                      f" | {fmt([r['oracle'] for r in rs]) if s == 'astrid_sp' else ''} |")
    md.append("")
    md.append("By nRF of the starting tree (all conditions and starts pooled, subsets of <= 25 taxa):\n")
    md.append("| start nRF | trees | % not convex | % clades | taxa to remove |")
    md.append("|---|---|---|---|---|")
    pts = [x for r in d["rows"] for x in r["starts"].values()]
    for lo, hi in ((0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1.01)):
        xs = [x["cap25"] for x in pts if lo <= x["nRF"] < hi]
        if xs:
            md.append(f"| {lo:.1f}-{min(hi, 1):.1f} | {len(xs)} | " + fmt(xs).replace(" / ", " | ") + " |")
    e = d.get("gtm_example")
    if e:
        md.append("")
        md.append(f"GTM's bundled example ({e['taxa']} taxa, guide nRF {e['guide_nRF']:.3f}): the 14 given subsets "
                  f"{fmt([e['given_subsets']])}; centroid subsets of the guide with <= 120 taxa "
                  f"({e['centroid_cap120_guide']['subsets']} subsets) {fmt([e['centroid_cap120_guide']])}.")
    md.append("")


def sweep():
    d = load("sweep")
    if not d:
        return
    md.append("## Moving taxa between oracle groups (c4, c8)\n")
    md.append("A fraction p of taxa permuted between groups (p = 1: random groups of the same sizes). Constraint trees "
              "without outgroups. Mean nFN of GTM; CAST and ASTRAL-III alone for reference.\n")
    md.append("| cond | p | % subsets not convex | est / ASTRID-SP | est / CAST | true / ASTRID-SP | true / CAST | GTM(est, CAST) − CAST |")
    md.append("|---|---|---|---|---|---|---|---|")
    for c in ("c4", "c8"):
        rs = [r for r in d["rows"] if r["cond"] == c]
        for p in sorted(rs[0]["p"], key=float):
            x = [r["p"][p] for r in rs]
            nc = 100 * sum(y["convexity"]["not_convex"] for y in x) / sum(y["convexity"]["subsets"] for y in x)
            cells = [np.mean([v(y["score"][k]) for y in x]) for k in ("est_ct/astrid_sp", "est_ct/cast", "true_ct/astrid_sp", "true_ct/cast")]
            md.append(f"| {c} | {p} | {nc:.0f}% | " + " | ".join(f"{z:.3f}" for z in cells) + " | " +
                      ci([v(r["p"][p]["score"]["est_ct/cast"]) - v(r["score"]["cast"]) for r in rs]) + " |")
        md.append(f"| {c} | CAST {np.mean([v(r['score']['cast']) for r in rs]):.3f}, ASTRAL-III "
                  f"{np.mean([v(r['score']['astral']) for r in rs]):.3f}, ASTRID-SP {np.mean([v(r['score']['astrid_sp']) for r in rs]):.3f} | | | | | | |")
    md.append("")


def clade():
    d = load("clade")
    if not d:
        return
    md.append("## Clade variants B and OB: GTM with centroid partition into 8 subsets\n")
    md.append("| variant | CAST | ASTRAL-III | ASTRID-SP | ASTRID-Cal | GTM / SP | GTM / Cal | GTM/SP − CAST | GTM/SP − ASTRID-SP | taxa ASTRAL could not place (SP, Cal) |")
    md.append("|---|---|---|---|---|---|---|---|---|---|")
    groups = collections.defaultdict(list)
    for r in d["rows"]:
        groups[f"{r['variant']}{r['level']}"].append(r)
    for k in sorted(groups):
        rs = groups[k]
        m = lambda x: np.mean([v(r["score"][x], "nRF") for r in rs])
        md.append(f"| {k} (nRF) | {m('cast'):.3f} | {m('astral'):.3f} | {m('astrid_sp'):.3f} | {m('astrid_cal'):.3f} | "
                  f"{m('gtm_centroid_astrid_sp'):.3f} | {m('gtm_centroid_astrid_cal'):.3f} | "
                  f"{ci([v(r['score']['gtm_centroid_astrid_sp'], 'nRF') - v(r['score']['cast'], 'nRF') for r in rs])} | "
                  f"{ci([v(r['score']['gtm_centroid_astrid_sp'], 'nRF') - v(r['score']['astrid_sp'], 'nRF') for r in rs])} | "
                  f"{sum(r['unplaced']['astrid_sp'] for r in rs)}, {sum(r['unplaced']['astrid_cal'] for r in rs)} |")
    md.append("")


def case():
    d = load("case")
    if not d:
        return
    md.append("## Case studies: GTM with centroid subsets of <= 120 taxa\n")
    md.append("Families monophyletic / genera monophyletic / nRF to the published tree.\n")
    ms = ["astral", "asteroid", "astrid_sp", "astrid_cal", "cast", "gtm_centroid_astrid_sp", "gtm_centroid_astrid_cal"]
    md.append("| dataset | " + " | ".join(ms) + " | subsets (SP) | unplaced (SP, Cal) |")
    md.append("|---" * (len(ms) + 3) + "|")
    for r in d["rows"]:
        s = r["score"]
        cell = lambda m: (f"{s[m].get('family', '-')} / {s[m].get('genus', '-')} / {s[m]['nrf']:.3f}" if m in s else "FAIL")
        md.append(f"| {r['ds']} | " + " | ".join(cell(m) for m in ms) +
                  f" | {r['subsets'].get('astrid_sp')} | {r['unplaced'].get('astrid_sp')}, {r['unplaced'].get('astrid_cal')} |")
    md.append("")


for f in (grid, convexity, sweep, clade, case):
    f()
open(f"{R}/gtm_followup.md", "w").write("\n".join(md) + "\n")
print("\n".join(md))
