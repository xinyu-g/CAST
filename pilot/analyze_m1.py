"""Gate for M1 (bound-constrained refill).

M1 counts as a method only if it beats both parents, the triangle fill (tri) and the branch-length fill (bl), on
both data types, on nRF and nQD, as a standalone tree and as a two-stage start. Internode data: the 340 runs of
twostage_ablation_<ds>_m1.json (njm, simphy, astral2), whose "start" scores are the standalone trees and "two"
scores the two-stage trees; c runs only for the gate (u2 matrices are complete, so every fill gives the same
tree there). Skims: skims_columbicola_bounds.json (30 masks; no gene trees, so no two-stage).
Differences are first minus second with 95% bootstrap intervals (analyze_full.summarize).

  python analyze_m1.py  ->  results/full/m1_gate.{md,json}
  python analyze_m1.py pos  ->  the fixed-position fills instead (tree_free.POS; *_pos rows,
                                skims_columbicola_position.json)  ->  results/full/pos_gate.{md,json}
"""
import json, os, sys
from analyze_full import summarize, fmt
HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
POS = len(sys.argv) > 1 and sys.argv[1] == "pos"
M1 = ["pos50_max", "pos75_max", "pos50_bl", "pos75_bl", "pos100_bl"] if POS else \
    ["bnd_bl", "bnd_cal", "bnd_bl_it", "bnd_bl_soft", "bnd_bl_bionj"]
FIX = os.environ.get("FIX") == "1"
TAG, SKIMS, OUT = ("_pos", "skims_columbicola_position", "pos_gate") if POS else ("_m1", "skims_columbicola_bounds", "m1_gate")
PARENTS = ["tri", "bl"]
OTHERS = ["calpy", "hyb", "xia"]


def internode():
    rows = []
    for ds in ("njm", "simphy", "astral2"):
        tag = "_fix" if FIX and ds != "simphy" else TAG  # FIX=1: fixed-matrix rows
        for r in json.load(open(f"{RES}/twostage_ablation_{ds}{tag}.json")):
            if r["cond"] != "u2":
                old = json.load(open(f"{HERE}/data/full/{ds}/{r['ils']}_{r['rep']}_{r['gt']}_{r['cond']}/row.json"))["score"]
                rows.append(r | {"dataset": ds, "astral": old.get("astral")})
    return rows


def diffs(rows, get, a, b, metric):
    d = []
    for r in rows:
        x, y = get(r, a), get(r, b)
        d.append(None if x in (None, "FAIL") or y in (None, "FAIL") else x[metric] - y[metric])
    return summarize(d)


def main():
    inter = internode()
    skims = [r for r in json.load(open(f"{RES}/{SKIMS}.json")) if r["cond"] != "full"]
    alias = {"tri": "tri_fme", "bl": "bl_upgma"}
    tables = {
        "internode, standalone": (inter, lambda r, m: r["start"].get(m)),
        "internode, two-stage": (inter, lambda r, m: r["two"].get(m)),
        "skims, standalone": (skims, lambda r, m: r["score"].get(alias.get(m, m))),
    }
    out, md = {}, ["# Fixed-position fills vs the parents" if POS else "# M1 gate: bound-constrained refill vs its parents", "",
                   "Script `pilot/analyze_m1.py`. First − second (negative = M1 better), 95% bootstrap CI. Internode = njm + "
                   "simphy + astral2 c runs (300); skims = Columbicola 30 masks. The gate needs every M1 − parent cell "
                   "below 0 with its CI below 0 for at least one M1 variant.", ""]
    for name, (rows, get) in tables.items():
        md += [f"## {name}", "", "| pair | nRF | nQD |", "|---|---|---|"]
        others = PARENTS + (OTHERS if name.startswith("internode") else ([] if POS else ["njs"]))
        if name == "internode, two-stage":
            others = others + ["astral"]
            get2 = lambda r, m, g=get: r["astral"] if m == "astral" else g(r, m)
        else:
            get2 = get
        for a in M1:
            for b in others:
                res = {mt: diffs(rows, get2, a, b, mt) for mt in ("nRF", "nQD")}
                out[f"{name}|{a}-{b}"] = res
                md.append(f"| {a} − {b} | {fmt(res['nRF'])} | {fmt(res['nQD'])} |")
        if name.startswith("internode"):
            md += ["", "By dataset (method − tri, nRF / nQD means):", "", "| dataset | " + " | ".join(M1) + " |", "|---|" + "---|" * len(M1)]
            for ds in ("njm", "simphy", "astral2"):
                R = [r for r in rows if r["dataset"] == ds]
                cells = [[diffs(R, get2, a, "tri", mt) for mt in ("nRF", "nQD")] for a in M1]
                md.append(f"| {ds} | " + " | ".join("-" if None in c else f"{c[0]['mean']:+.3f} / {c[1]['mean']:+.3f}" for c in cells) + " |")
        md.append("")
    gate = {}
    for a in M1:
        ok = True
        for name in tables:
            for b in PARENTS:
                for mt in ("nRF", "nQD"):
                    s = out[f"{name}|{a}-{b}"][mt]
                    ok &= s is not None and s["ci"][1] < 0
        gate[a] = ok
    md += ["## Gate", "", "| M1 variant | passes |", "|---|---|"] + [f"| {a} | {'yes' if v else 'no'} |" for a, v in gate.items()] + [""]
    json.dump({"pairs": out, "gate": gate}, open(f"{RES}/{OUT}{'_fix' if FIX else ''}.json", "w"), indent=1)
    open(f"{RES}/{OUT}{'_fix' if FIX else ''}.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
