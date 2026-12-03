"""CAST-Tri and three-start CAST (2026-11-29).

Question: does Asteroid started from the triangle-fill tree (JolyTree fill + FastME, tree_free.triangle_fill +
tree_free.fastme) do as well as CAST-SP / CAST-Cal, and does a third start help?
For every run dir the three stage-1 trees are recomputed here with cast.py's own code (cast.sp_fill, cast.cal_fill,
tree_free.fastme) plus the triangle fill, and Asteroid -t runs from each (cast.asteroid), so all three starts are
run identically in this experiment. D is built as in cast.py (taxa sorted from genes.tre, corrected.gene_matrices,
corrected.average); the gene file is copied to a temporary dir so the genes.npz cache of the run dir is neither
read nor written.
  CAST   = the better Asteroid score of SP and Cal (tie to Cal, as cast.py)
  CAST3  = the best score of SP, Cal and Tri (ties: Cal, then SP, then Tri)
New files in each run dir carry the prefix tri3.; existing files are not touched.

  python tri_start.py run [workers] [sets]   sets: njm,frag,clade,rand  ->  <dir>/tri3.json
  python tri_start.py collect                ->  results/full/tri_start.{json,md}
"""
import json, os, re, shutil, sys, tempfile, statistics as S
from multiprocessing import Pool
import numpy as np
import dendropy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cast, metrics, corrected as co, tree_free as tf, report_stats as rs

SETS = {"njm": (f"{HERE}/data/full/njm", r"^(10M|500K)_\d+_(est|true)_(c2|c4|c8)$"),
        "frag": (f"{HERE}/data/full/njm_frag", r"^(10M|500K)_\d+_(est|true)_f\d+$"),
        "clade": (f"{HERE}/data/full/njm_clade", r"^(10M|500K)_\d+_(est|true)_(B|O|OB)\d$"),
        "rand": (f"{HERE}/data/full/njm_rand", r"^(10M|500K)_\d+_(est|true)_r\d$")}  # added 2026-12-01
OUT = f"{HERE}/results/full/tri_start"
STARTS = ("sp", "cal", "tri")


def run_one(d):
    path = f"{d}/tri3.json"
    if os.path.exists(path):
        return json.load(open(path))
    genes = f"{d}/genes.tre"
    taxa = sorted({l.taxon.label for line in open(genes) if line.strip()
                   for l in dendropy.Tree.get(data=line, schema="newick").leaf_node_iter()})
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copy(genes, f"{tmp}/genes.tre")
        G, _ = co.gene_matrices(f"{tmp}/genes.tre", taxa)
    D = co.average(G)
    np.fill_diagonal(D, 0)
    ref = tf.read_taxa(d)
    pre = f"{d}/tri3"
    out = {"run": os.path.basename(d), "missing_frac": round(float(np.isnan(D[~np.eye(len(D), dtype=bool)]).mean()), 4),
           "taxa_match_mD": sorted(ref) == taxa, "stage1": {}, "asteroid": {}, "score": {}}
    T, fb = tf.triangle_fill(D)
    out["tri_fallback"] = int(fb)
    fills = {"sp": cast.sp_fill(D), "cal": cast.cal_fill(D, taxa, f"{pre}.cal"), "tri": T}
    sfile = f"{d}/species.tre"
    for s, F in fills.items():
        start = tf.fastme(F, taxa, f"{pre}.{s}")
        out["stage1"][s] = metrics.fn_fp(start, sfile, taxa) if start else "FAIL"
        if start is None:
            continue
        tre, sc = cast.asteroid(genes, start, f"{pre}.cast_{s}")
        out["asteroid"][s] = sc
        out["score"][f"cast_{s}"] = metrics.fn_fp(tre, sfile, taxa)
    sc = out["asteroid"]
    if "sp" in sc or "cal" in sc:
        out["pick2"] = max((s for s in ("cal", "sp") if s in sc), key=lambda s: sc[s])
        out["score"]["cast"] = out["score"][f"cast_{out['pick2']}"]
    if sc:
        out["pick3"] = max((s for s in ("cal", "sp", "tri") if s in sc), key=lambda s: sc[s])
        out["score"]["cast3"] = out["score"][f"cast_{out['pick3']}"]
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({"run": out["run"], "pick3": out.get("pick3"),
                      "nRF": {m: v["nRF"] if isinstance(v, dict) else v for m, v in out["score"].items()}}), flush=True)
    return out


def dirs(sets):
    out = []
    for s in sets:
        root, pat = SETS[s]
        out += [f"{root}/{x}" for x in sorted(os.listdir(root)) if re.match(pat, x)]
    return out


def table(rows):
    """{run: {method: nRF}} with stage-1 trees as spfill/calfill/trifill."""
    t = {}
    for r in rows:
        x = {m: rs.nrf(v) for m, v in r["score"].items()}
        x |= {f"{s}fill": rs.nrf(v) for s, v in r["stage1"].items()}
        x["pick3"], x["pick2"] = r.get("pick3"), r.get("pick2")
        x["asteroid"] = r["asteroid"]
        t[r["run"]] = x
    return t


def collect():
    old = {"njm": rs.study_combination(200), "frag": rs.other_pattern("frag"), "clade": rs.clade(),
           "rand": rs.other_pattern("rand")}
    res, md = {}, ["# CAST-Tri and three-start CAST (tri_start.py)", "",
                   "All starts recomputed with cast.py's fills + FastME; Asteroid -t from each (macOS binary). "
                   "Paired nRF differences (first − second; negative = first better), 95% bootstrap interval, "
                   "sign-flip p, Holm within each pattern's family (cast_* tests only; trifill tests are descriptive).",
                   "", "Notes: stage-1 trees match the existing results in every run. For njm the existing CAST rows "
                   "(njm_g200.json) were run on ada (Linux Asteroid build); macOS Asteroid from the same start "
                   "differs in about half the runs (this laptop's own earlier CAST, cal1_all.json, matches 116/120). "
                   "Asteroid's scores.txt has two decimals, so ties among starts are frequent and the tie rule "
                   "(Cal, then SP, then Tri) decides many picks; see all3_tied / tied_top_diff_nRF.", ""]
    M = ["trifill", "spfill", "calfill", "cast_sp", "cast_cal", "cast_tri", "cast", "cast3"]
    for name in SETS:
        rows = [json.load(open(f"{d}/tri3.json")) for d in dirs([name]) if os.path.exists(f"{d}/tri3.json")]
        if not rows:
            continue
        t = table(rows)
        grp = lambda k: (k.split("_")[3].rstrip("0123456789") if name == "clade" else k.split("_")[3])
        groups = {"all": list(t)}
        for k in t:
            groups.setdefault(grp(k), []).append(k)
        # agreement with existing results
        agree = {}
        for m in ("spfill", "calfill", "cast_sp", "cast_cal", "cast"):
            pairs = [(t[k][m], old[name][k].get(m)) for k in t if k in old[name]
                     and t[k].get(m) is not None and old[name][k].get(m) is not None]
            agree[m] = {"n": len(pairs), "equal": sum(abs(a - b) < 1e-9 for a, b in pairs),
                        "mean_new": round(S.mean(a for a, _ in pairs), 4), "mean_old": round(S.mean(b for _, b in pairs), 4),
                        "mean_abs_diff": round(S.mean(abs(a - b) for a, b in pairs), 4)} if pairs else None
        means = {g: {m: round(S.mean(v), 4) if (v := [t[k][m] for k in ks if t[k].get(m) is not None]) else None
                     for m in M} for g, ks in groups.items()}
        picks = {g: {s: sum(t[k]["pick3"] == s for k in ks) for s in STARTS} for g, ks in groups.items()}

        def top(k):  # starts reaching the best score (scores.txt has 2 decimals, so ties are common)
            a = t[k]["asteroid"]
            return sorted(s for s in a if a[s] == max(a.values()))
        for g, ks in groups.items():
            picks[g] |= {"unique_best_" + s: sum(top(k) == [s] for k in ks) for s in STARTS}
            picks[g]["all3_tied"] = sum(len(top(k)) == 3 for k in ks)
            picks[g]["tied_top_diff_nRF"] = sum(len({t[k][f"cast_{s}"] for s in top(k)}) > 1 for k in ks)
        # does Tri reach a strictly higher score than both others, and how often does CAST3 change the tree's nRF
        fam = []
        for g, ks in groups.items():
            rws = [t[k] for k in ks]
            for a, b in (("cast_tri", "cast_sp"), ("cast_tri", "cast_cal"), ("cast3", "cast"), ("trifill", "spfill"),
                         ("trifill", "calfill")):
                c = rs.compare(rws, a, b)
                if c:
                    fam.append(c | {"group": g})
        rs.holm([c for c in fam if c["first"].startswith("cast")])
        res[name] = {"n": len(rows), "agreement": agree, "means": means, "pick3": picks, "tests": fam,
                     "fails": {m: sum(t[k].get(m) is None for k in t) for m in M}}
        md += [f"## {name} ({len(rows)} runs)", "", "Agreement with existing results (nRF): " + json.dumps(agree), "",
               "| group | " + " | ".join(M) + " |", "|" + "---|" * (len(M) + 1)]
        md += [f"| {g} | " + " | ".join(f"{v:.4f}" if v is not None else "-" for v in means[g].values()) + " |"
               for g in groups]
        md += ["", "CAST3 picks (sp/cal/tri): " + json.dumps(picks), ""]
        for c in fam:
            ph = f' p_holm={c["p_holm"]:.4f}' if "p_holm" in c else " (not in Holm family)"
            md.append(f'- {c["group"]}: {c["first"]} − {c["second"]}: {c["mean"]:+.4f} [{c["ci"][0]:+.4f}, '
                      f'{c["ci"][1]:+.4f}] n={c["n"]} W/T/L {c["W"]}/{c["T"]}/{c["L"]} p={c["p"]:.4f}{ph}')
        md.append("")
    json.dump(res, open(f"{OUT}.json", "w"), indent=1)
    open(f"{OUT}.md", "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        os.nice(19)
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
        sets = sys.argv[3].split(",") if len(sys.argv) > 3 else ["njm"]
        with Pool(w) as p:
            p.map(run_one, dirs(sets), chunksize=1)
    else:
        collect()
