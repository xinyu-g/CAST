"""How much does CAST's tie rule matter? (2026-11-29)

CAST keeps the Asteroid run (SP start vs Cal start) with the lower objective L; on an exact tie in L it takes Cal.
Using the exact L of every tri3 final tree (prec.rescore.py -> <run>/prec.json) and the nRF already stored in
<run>/tri3.json, three tie rules are compared without rerunning any search:
  tie_cal   ties -> Cal (current CAST; equals tri3 "cast" and prec.rescore "cast_new")
  tie_sp    ties -> SP
  tie_qs    ties -> the tree with the higher ASTRAL-III quartet score (astral.5.7.8.jar -q, gene trees genes.tre);
            if the quartet scores also tie, Cal. Only tied runs are scored; scores are cached in
            results/full/tie_rule.quartets.json (temporary ASTRAL output goes to a temp dir, run dirs are only read).
Paired nRF differences (first - second; negative = first better), 95% bootstrap interval, sign-flip p
(report_stats.compare). Family A (tie rules: tie_sp - tie_cal, tie_qs - tie_cal) is Holm-adjusted within each pattern;
family B (each rule vs CAST-SP and CAST-Cal alone) is Holm-adjusted within each pattern separately.

  python tie_rule.py   ->  results/full/tie_rule.{json,md}
"""
import json, os, re, subprocess, sys, tempfile, statistics as S
from fractions import Fraction
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import report_stats as rs

SETS = {"njm": (f"{HERE}/data/full/njm", r"^(10M|500K)_\d+_(est|true)_(c2|c4|c8)$"),
        "frag": (f"{HERE}/data/full/njm_frag", r"^(10M|500K)_\d+_(est|true)_f\d+$"),
        "clade": (f"{HERE}/data/full/njm_clade", r"^(10M|500K)_\d+_(est|true)_(B|O|OB)\d$")}
OUT = f"{HERE}/results/full/tie_rule"
QCACHE = f"{OUT}.quartets.json"
ASTRAL = os.path.expanduser("~/miniconda3/envs/cs581pilot/share/astral-tree-5.7.8-1/astral.5.7.8.jar")
RULES = ("tie_cal", "tie_sp", "tie_qs")


def dirs(name):
    root, pat = SETS[name]
    return [f"{root}/{x}" for x in sorted(os.listdir(root)) if re.match(pat, x)]


def group(name, run):
    p = run.split("_")
    if name == "njm":
        return f"{p[2]}_{p[3]}"            # est_c8 etc.
    if name == "clade":
        return p[3].rstrip("0123456789")   # B / O / OB
    return p[3]                            # f25 / f50 / f75


def quartet_score(args):
    d, s = args
    with tempfile.TemporaryDirectory() as tmp:
        p = subprocess.run(["java", "-Xmx4g", "-jar", ASTRAL, "-q", f"{d}/tri3.cast_{s}.bestTree.newick",
                            "-i", f"{d}/genes.tre", "-o", f"{tmp}/o.tre"], capture_output=True, text=True, check=True)
    return f"{os.path.basename(d)}:{s}", int(re.search(r"Final quartet score is: (\d+)", p.stderr).group(1))


def load():
    rows = {}
    for name in SETS:
        rows[name] = []
        for d in dirs(name):
            tri, pr = json.load(open(f"{d}/tri3.json")), json.load(open(f"{d}/prec.json"))
            ex = {s: Fraction(v) for s, v in pr["exact"].items() if s in ("sp", "cal")}  # exact score = -L
            nrf = {s: rs.nrf(tri["score"].get(f"cast_{s}")) for s in ("sp", "cal")}
            rows[name].append({"dir": d, "run": tri["run"], "group": group(name, tri["run"]), "ex": ex, "nrf": nrf,
                               "tri_cast": rs.nrf(tri["score"].get("cast")), "tri_pick2": tri.get("pick2")})
    return rows


def main():
    rows = load()
    # quartet scores for exact SP/Cal ties only
    cache = json.load(open(QCACHE)) if os.path.exists(QCACHE) else {}
    todo = [(r["dir"], s) for rr in rows.values() for r in rr
            if len(r["ex"]) == 2 and r["ex"]["sp"] == r["ex"]["cal"] for s in ("sp", "cal")
            if f'{r["run"]}:{s}' not in cache]
    if todo and os.path.exists(ASTRAL):
        with Pool(4) as p:
            for k, v in p.imap_unordered(quartet_score, todo):
                cache[k] = v
        json.dump(cache, open(QCACHE, "w"), indent=0, sort_keys=True)
    have_qs = os.path.exists(ASTRAL)

    res, md = {}, ["# Tie rule for two-start CAST (tie_rule.py)", "",
                   "Exact L from prec.rescore.py, nRF from tri3.json (no search rerun). tie_cal = ties to Cal (current "
                   "CAST); tie_sp = ties to SP; tie_qs = ties to the higher ASTRAL-III quartet score (astral 5.7.8 -q), "
                   "then Cal. Paired nRF differences first − second (negative = first better), 95% bootstrap interval, "
                   "sign-flip p; family A (tie_sp − tie_cal, tie_qs − tie_cal) and family B (rules vs CAST-SP / "
                   "CAST-Cal) Holm-adjusted separately within each pattern.", ""]
    for name, rr in rows.items():
        tab = []
        for r in rr:
            ex, nrf = r["ex"], r["nrf"]
            t = {"run": r["run"], "group": r["group"], "cast_sp": nrf["sp"], "cast_cal": nrf["cal"]}
            if len(ex) < 2:  # one start failed: every rule takes the other
                s = next(iter(ex)) if ex else None
                pk = {k: s for k in RULES}
                tie = False
            else:
                tie = ex["sp"] == ex["cal"]
                best = "sp" if ex["sp"] > ex["cal"] else "cal"
                if tie:
                    qs = {s: cache.get(f'{r["run"]}:{s}') for s in ("sp", "cal")}
                    t["qs_sp"], t["qs_cal"] = qs["sp"], qs["cal"]
                    qpick = ("sp" if qs["sp"] > qs["cal"] else "cal") if None not in qs.values() else None
                    pk = {"tie_cal": "cal", "tie_sp": "sp", "tie_qs": qpick}
                else:
                    pk = {k: best for k in RULES}
            assert pk["tie_cal"] == r["tri_pick2"], r["run"]
            t["tie"] = tie
            t["tie_diff_nRF"] = tie and nrf["sp"] != nrf["cal"]
            t["qs_tie"] = tie and t.get("qs_sp") is not None and t["qs_sp"] == t["qs_cal"]
            for k in RULES:
                t[f"pick_{k}"] = pk[k]
                t[k] = nrf[pk[k]] if pk[k] else None
            assert t["tie_cal"] == r["tri_cast"], r["run"]
            tab.append(t)
        groups = {"all": tab}
        for t in tab:
            groups.setdefault(t["group"], []).append(t)
        summ, famA, famB = {}, [], []
        for g, ts in groups.items():
            summ[g] = {"n": len(ts), "exact_ties": sum(t["tie"] for t in ts),
                       "changed_sp_vs_cal": sum(t["pick_tie_sp"] != t["pick_tie_cal"] for t in ts),
                       "changed_diff_nRF": sum(t["tie_diff_nRF"] for t in ts),
                       "sp_better_on_tie": sum(t["tie"] and t["cast_sp"] < t["cast_cal"] for t in ts),
                       "cal_better_on_tie": sum(t["tie"] and t["cast_cal"] < t["cast_sp"] for t in ts),
                       "qs_ties_among_ties": sum(t["qs_tie"] for t in ts),
                       "changed_qs_vs_cal": sum(t["pick_tie_qs"] != t["pick_tie_cal"] for t in ts),
                       **{m: round(S.mean(v), 4) if (v := [t[m] for t in ts if t[m] is not None]) else None
                          for m in ("cast_sp", "cast_cal") + RULES}}
            for a, b in (("tie_sp", "tie_cal"), ("tie_qs", "tie_cal")):
                c = rs.compare(ts, a, b)
                if c:
                    famA.append(c | {"group": g})
            for a in RULES[:2]:
                for b in ("cast_sp", "cast_cal"):
                    c = rs.compare(ts, a, b)
                    if c:
                        famB.append(c | {"group": g})
        rs.holm(famA); rs.holm(famB)
        res[name] = {"summary": summ, "family_A": famA, "family_B": famB, "rows": tab}
        md += [f"## {name} ({len(tab)} runs)", "",
               "| group | n | exact ties | choice changes (SP vs Cal rule) | of which nRF differs | SP better / Cal "
               "better on ties | QS also tied | CAST-SP | CAST-Cal | ties→Cal | ties→SP | ties→QS |",
               "|" + "---|" * 12]
        for g, s in summ.items():
            md.append(f"| {g} | {s['n']} | {s['exact_ties']} | {s['changed_sp_vs_cal']} | {s['changed_diff_nRF']} | "
                      f"{s['sp_better_on_tie']} / {s['cal_better_on_tie']} | {s['qs_ties_among_ties']} | "
                      f"{s['cast_sp']:.4f} | {s['cast_cal']:.4f} | {s['tie_cal']:.4f} | {s['tie_sp']:.4f} | "
                      f"{s['tie_qs']:.4f} |")
        for lab, fam in (("Family A (tie rules)", famA), ("Family B (rules vs single starts)", famB)):
            md += ["", f"{lab}:", ""]
            for c in fam:
                md.append(f'- {c["group"]}: {c["first"]} − {c["second"]}: {c["mean"]:+.4f} [{c["ci"][0]:+.4f}, '
                          f'{c["ci"][1]:+.4f}] n={c["n"]} W/T/L {c["W"]}/{c["T"]}/{c["L"]} p={c["p"]:.4f} '
                          f'p_holm={c["p_holm"]:.4f}')
        md.append("")
    if not have_qs:
        md.append("ASTRAL-III jar not found; tie_qs equals tie_cal.")
    json.dump(res, open(f"{OUT}.json", "w"), indent=1)
    open(f"{OUT}.md", "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
