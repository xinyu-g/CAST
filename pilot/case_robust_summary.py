"""Summary of case_robust.jsonl (2026-11-18): per dataset, CAST against Asteroid -r 10 and ASTRAL-III across Asteroid
seeds (seed 1 = the original run, from pyron_*.json / fish_v2_*.json) and the leave-one-locus-out jackknife.

  python case_robust_summary.py  ->  results/full/case_robust_summary.{json,md}
"""
import collections, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results/full"


def original(ds):
    """Seed-1 row in the format of case_robust.py: method -> {family, genus, nrf}."""
    if ds.startswith("pyron"):
        r = json.load(open(f"{R}/{ds}.json"))
        mono = lambda rank, m: r["monophyly"][rank][m]["monophyletic"]
    else:
        r = json.load(open(f"{R}/fish_v2_{ds.split('_')[1]}.json"))
        mono = lambda rank, m: r[f"{rank}_monophyly"][m]["monophyletic"]
    pick = "cast_" + r["cast_pick"] if not r["cast_pick"].startswith("cast") else r["cast_pick"]
    out = {}
    for m in ("asteroid", "astral", "cast_sp", "cast_cal"):
        out[m] = {"family": mono("family", m), "genus": mono("genus", m), "nrf": r["nrf_to_reference"][m]}
    out["cast"] = out[pick]
    return out


def wtl(pairs, better):
    w = sum(better(a, b) for a, b in pairs)
    t = sum(a == b for a, b in pairs)
    return [w, t, len(pairs) - w - t]


def main():
    rows = [json.loads(l) for l in open(f"{R}/case_robust.jsonl")]
    by = collections.defaultdict(lambda: {"seed": [], "jack": []})
    for r in rows:
        by[r["ds"]][r["kind"]].append(r)
    out, md = {}, ["# Robustness of the case studies (case_robust.py)\n",
                   "Seeds: Asteroid -r 10 and CAST's Asteroid stage with seeds 1-5 (seed 1 = original run). Jackknife: "
                   "one locus dropped, all methods rerun. W/T/L = replicates where CAST is better / tied / worse "
                   "(families: more monophyletic; nRF: lower).\n",
                   "| dataset | seeds: CAST fam / nRF | seeds: Asteroid fam range / nRF range | seeds CAST vs Asteroid fam W/T/L "
                   "| nRF W/T/L | jackknife n | jk CAST vs Asteroid fam W/T/L | nRF W/T/L | mean nRF diff "
                   "| jk CAST vs ASTRAL fam W/T/L | nRF W/T/L | mean nRF diff | CAST pick SP/Cal |",
                   "|---" * 13 + "|"]
    for ds in sorted(by):
        o = original(ds)
        seeds = [{"x": 1, "score": o}] + sorted(by[ds]["seed"], key=lambda r: r["x"])
        jk = by[ds]["jack"]
        sc = lambda rs, m, k: [r["score"][m][k] for r in rs]
        famc, fama = sc(seeds, "cast", "family"), sc(seeds, "asteroid", "family")
        nrfc, nrfa = sc(seeds, "cast", "nrf"), sc(seeds, "asteroid", "nrf")
        res = {"seeds": {"cast_family": famc, "asteroid_family": fama, "cast_nrf": nrfc, "asteroid_nrf": nrfa,
                         "fam_wtl": wtl(list(zip(famc, fama)), lambda a, b: a > b),
                         "nrf_wtl": wtl(list(zip(nrfc, nrfa)), lambda a, b: a < b)}}
        j = {}
        for other in ("asteroid", "astral"):
            f = list(zip(sc(jk, "cast", "family"), sc(jk, other, "family")))
            n = list(zip(sc(jk, "cast", "nrf"), sc(jk, other, "nrf")))
            j[other] = {"fam_wtl": wtl(f, lambda a, b: a > b), "nrf_wtl": wtl(n, lambda a, b: a < b),
                        "mean_nrf_diff": round(sum(a - b for a, b in n) / len(n), 4)}
        res["jack"] = {"n": len(jk), "pick": collections.Counter(r["pick"] for r in jk)} | j
        out[ds] = res
        s, J = res["seeds"], res["jack"]
        f3 = lambda x: "/".join(map(str, x))
        md.append(f"| {ds} | {min(famc)}-{max(famc)} / {min(nrfc):.3f}-{max(nrfc):.3f} | {min(fama)}-{max(fama)} / "
                  f"{min(nrfa):.3f}-{max(nrfa):.3f} | {f3(s['fam_wtl'])} | {f3(s['nrf_wtl'])} | {J['n']} | "
                  f"{f3(J['asteroid']['fam_wtl'])} | {f3(J['asteroid']['nrf_wtl'])} | {J['asteroid']['mean_nrf_diff']:+.4f} | "
                  f"{f3(J['astral']['fam_wtl'])} | {f3(J['astral']['nrf_wtl'])} | {J['astral']['mean_nrf_diff']:+.4f} | "
                  f"{J['pick'].get('cast_sp', 0)}/{J['pick'].get('cast_cal', 0)} |")
    json.dump(out, open(f"{R}/case_robust_summary.json", "w"), indent=1)
    open(f"{R}/case_robust_summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
