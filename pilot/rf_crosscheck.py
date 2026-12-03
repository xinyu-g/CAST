"""Cross-check of the project's nRF against ete3 (2026-11-17).

Step 1 (env cs581pilot):  python rf_crosscheck.py collect  ->  results/full/rf_crosscheck_pairs.json
  Tree pairs with nRF from metrics.fn_fp, onekp.nrf and pilot.nrf (all DendroPy-based) and the value stored in the
  results JSON. Pairs: every method tree of njm_random_studies / njm_fragmentary against the true species tree,
  the NJMerge main methods of njm_v2.json (first 40 runs), and every case-study tree (pyron, fish) against its
  published reference.
Step 2 (any env with ete3 3.1.3):  python rf_crosscheck.py compare  ->  results/full/rf_crosscheck.{json,md}
  ete3 Tree.robinson_foulds(unrooted_trees=True), normalized by 2(n - 3) as in the project.
"""
import glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results/full"
PAIRS = f"{R}/rf_crosscheck_pairs.json"


def collect():
    sys.argv = sys.argv[:1] + ["/nonexistent", "1"]
    sys.path.insert(0, HERE)
    import dendropy, metrics, onekp, pilot
    out = []

    def add(src, est, true, stored):
        if not (metrics.ok(est) and metrics.ok(true)):
            return
        taxa = sorted(l.taxon.label for l in dendropy.Tree.get(path=true, schema="newick", preserve_underscores=True)
                      .leaf_node_iter())
        out.append({"src": src, "est": est, "true": true, "stored": stored, "n": len(taxa),
                    "metrics": metrics.fn_fp(est, true, taxa)["nRF"], "onekp": onekp.nrf(est, true, taxa),
                    "pilot": round(pilot.nrf(true, est), 4)})

    for f in ("njm_random_studies", "njm_fragmentary"):
        for r in json.load(open(f"{R}/{f}.json")):
            for m, p in ((m, p) for m, p in r["trees"].items() if p):
                s = r["score"].get(m)
                add(f"{f}:{m}", p, f"{os.path.dirname(p)}/species.tre", s["nRF"] if isinstance(s, dict) else None)
    files = {"astral": "m.astral.tre", "asteroid": "m.asteroid.bestTree.newick", "astrid2p": "m.astrid2p.tre",
             "njs": "v2.njs.tre", "bionjs": "v2.bionjs.tre", "mvrs": "v2.mvrs.tre"}
    for r in json.load(open(f"{R}/njm_v2.json"))[:40]:
        d = f"{HERE}/data/full/njm/{r['run']}"
        for m, fn in files.items():
            s = r["score"].get(m)
            add(f"njm_v2:{m}", f"{d}/{fn}", f"{d}/species.tre", s["nRF"] if isinstance(s, dict) else None)
    import pyron
    for res in glob.glob(f"{R}/pyron_*.json") + glob.glob(f"{R}/fish_v2_*.json"):
        r = json.load(open(res))
        name = os.path.basename(res)[:-5]
        d = f"{HERE}/data/full/" + (name if name.startswith("pyron") else f"fish_{name[8:]}_nuc")
        tf = dict(pyron.FILES, cast=None)
        for m, v in r["nrf_to_reference"].items():
            fn = tf.get(m) or (f"cast_{r['cast_pick']}.bestTree.newick" if m == "cast" else None)
            if fn:
                add(f"{name}:{m}", f"{d}/m.{fn}", f"{d}/reference.tre", v)
    json.dump(out, open(PAIRS, "w"), indent=0)
    print(len(out), "pairs")


def compare():
    from ete3 import Tree
    sys.setrecursionlimit(50000)  # 2,460-taxon Squamata trees
    pairs = json.load(open(PAIRS))
    rows, by = [], {}
    for p in pairs:
        a, b = Tree(open(p["est"]).read().strip(), format=1), Tree(open(p["true"]).read().strip(), format=1)
        rf, _ = a.robinson_foulds(b, unrooted_trees=True)[:2]
        e = rf / (2 * (p["n"] - 3))
        p["ete3"] = e
        d = {k: abs(e - p[k]) for k in ("metrics", "onekp", "pilot")}
        if p["stored"] is not None:
            d["stored"] = abs(e - p["stored"])
        p["absdiff"] = d
        src = p["src"].split(":")[0]
        s = by.setdefault(src, {"pairs": 0, "max_absdiff": {}})
        s["pairs"] += 1
        for k, v in d.items():
            s["max_absdiff"][k] = max(s["max_absdiff"].get(k, 0), v)
        rows.append(p)
    json.dump({"by_source": by, "pairs": rows}, open(f"{R}/rf_crosscheck.json", "w"), indent=0)
    md = ["# nRF cross-check against ete3 (rf_crosscheck.py)\n",
          "Max |ete3 − value| per source. Stored values are rounded to 3 or 4 decimals.\n",
          "| source | pairs | metrics.fn_fp | onekp.nrf | pilot.nrf | stored |", "|---|---|---|---|---|---|"]
    for src, s in by.items():
        m = s["max_absdiff"]
        md.append(f"| {src} | {s['pairs']} | " + " | ".join(f"{m.get(k, float('nan')):.4f}" for k in
                                                            ("metrics", "onekp", "pilot", "stored")) + " |")
    open(f"{R}/rf_crosscheck.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    {"collect": collect, "compare": compare}[sys.argv[1]]()
