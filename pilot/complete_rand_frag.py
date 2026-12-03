"""Complete comparisons on random and fragmentary deletion (2026-11-16/17): mean nRF of every method and paired
bootstrap CIs for CAST against each method.

Sources: NJ*, ASTRAL-III, Asteroid -r 10 from njm_random_studies.json / njm_fragmentary.json; BioNJ*, MVR*, modified
ASTRID-2, triangle fill, ASTRAL-IV, Asteroid -r 0, MF, AE from <set>_extra.json (njm_clade_extra.py with EXTRA_SET);
CAST = one-round two-start CAST from cal1_all.json. Paired differences CAST - method per dataset, percentile bootstrap
over datasets (analyze.boot_ci: 2000 resamples, seed 0); negative means CAST is more accurate.

  python complete_rand_frag.py  ->  results/full/complete_rand_frag.{json,md}
"""
import collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze import boot_ci

R = f"{os.path.dirname(os.path.abspath(__file__))}/results/full"
M = ["njs", "bionjs", "mvrs", "astrid2p", "tri", "astral", "astral4", "asteroid", "asteroid_r0", "mf", "ae", "cast"]
NAME = {"njs": "NJ*", "bionjs": "BioNJ*", "mvrs": "MVR*", "astrid2p": "mod. ASTRID-2", "tri": "tri", "astral": "ASTRAL-III",
        "astral4": "ASTRAL-IV", "asteroid": "Asteroid -r 10", "asteroid_r0": "Asteroid -r 0", "mf": "MF", "ae": "AE",
        "cast": "CAST"}
g = lambda v: v["nRF"] if isinstance(v, dict) else None


def load():
    cal = {(r["set"], r["run"]): r for r in json.load(open(f"{R}/cal1_all.json"))}
    rows = []
    for s, main, short in (("njm_rand", "njm_random_studies", "rand"), ("njm_frag", "njm_fragmentary", "frag")):
        ex = {r["run"]: r for r in json.load(open(f"{R}/{s}_extra.json"))}
        for r in json.load(open(f"{R}/{main}.json")):
            run = f'{r["ils"]}_{r["rep"]}_{r["gt"]}_{r["cond"]}'
            sc = {m: g(r["score"].get(m)) for m in ("njs", "astral", "asteroid")}
            sc |= {m: g(v) for m, v in ex[run]["score"].items()}
            sc["cast"] = g(cal[(short, run)]["score"]["cast"])
            rows.append({"set": s, "cond": r["cond"], "gt": r["gt"], "run": run, "nRF": sc})
    return rows


def main():
    rows = load()
    cells = collections.defaultdict(list)
    for r in rows:
        for gt in (r["gt"], "all"):
            cells[(r["set"], r["cond"], gt)].append(r)
    out, md = {}, ["# Complete comparisons on random and fragmentary deletion (complete_rand_frag.py)\n",
                   "Mean nRF; paired CAST - method with 95% bootstrap CI over datasets (negative: CAST more accurate);",
                   "W/T/L = datasets where CAST is better / tied / worse.\n"]
    for key in sorted(cells):
        rs = cells[key]
        mean = {m: float(np.mean(v)) for m in M if (v := [r["nRF"][m] for r in rs if r["nRF"].get(m) is not None])}
        diff = {}
        for m in M[:-1]:
            d = [r["nRF"]["cast"] - r["nRF"][m] for r in rs if r["nRF"].get(m) is not None and r["nRF"]["cast"] is not None]
            if len(d) >= 3:
                lo, hi = boot_ci(d)
                diff[m] = {"n": len(d), "mean": round(float(np.mean(d)), 4), "ci": [round(float(lo), 4), round(float(hi), 4)],
                           "W": sum(x < 0 for x in d), "T": sum(x == 0 for x in d), "L": sum(x > 0 for x in d)}
        out["/".join(key)] = {"n": len(rs), "mean": {m: round(x, 4) for m, x in mean.items()}, "cast_minus": diff}
        md += [f"## {key[0]} {key[1]}, gene trees: {key[2]} (n = {len(rs)})\n",
               "| method | mean nRF | CAST - method | 95% CI | W/T/L |", "|---|---|---|---|---|"]
        for m in M:
            if m == "cast":
                md.append(f"| CAST | {mean['cast']:.3f} | | | |")
            elif m in diff:
                x = diff[m]
                md.append(f"| {NAME[m]} | {mean[m]:.3f} | {x['mean']:+.3f} | [{x['ci'][0]:+.3f}, {x['ci'][1]:+.3f}] | "
                          f"{x['W']}/{x['T']}/{x['L']}" + (f" (n = {x['n']})" if x["n"] < len(rs) else "") + " |")
        md.append("")
    json.dump(out, open(f"{R}/complete_rand_frag.json", "w"), indent=1)
    open(f"{R}/complete_rand_frag.md", "w").write("\n".join(md))


if __name__ == "__main__":
    main()
