"""Statistics and tables for the final report (2026-11-25).

Every comparison is a paired nRF difference (first minus second, negative = first more accurate) over runs where both
methods returned a tree: mean, 95% bootstrap interval (2,000 resamples), wins/ties/losses, and a two-sided paired
sign-flip permutation p-value (10,000 flips). p-values are Holm-adjusted within each family of comparisons.

Sources (all CAST values are two-start CAST with the one-round calibrated fill):
  study combination   njm_g200/500/1000.json (njm_genes.py, ada) for every method it runs; AE, MF, the triangle fill
                      and released ASTRID-2 from njm_v2.json (200 genes, same datasets, methods unchanged).
                      In full and u2 the matrix is complete, so SP-tree = Cal-tree and CAST-SP = CAST-Cal.
  random studies      njm_random_studies.json (NJ*, ASTRAL-III, Asteroid -r 10), njm_rand_extra.json, njm_random_spfill
                      .json (SP-tree, CAST-SP), cal1_all.json (Cal-tree, CAST-Cal, CAST)
  fragmentary taxa    njm_fragmentary.json, njm_frag_extra.json, cal1_all.json
  clade-based         njm_clade.json, njm_clade_extra.json (variants B, O, OB)
  ASTRAL-II           astral2_cast_v2.json (astral2_cast.py, ada): CAST, its stages, ASTRAL-III, ASTRAL-IV (family 4)

  python report_stats.py  ->  results/full/report_stats.{json,md}
"""
import json, os, random, statistics as S
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results/full"
L = lambda f: json.load(open(f"{R}/{f}"))
NAMES = {"astral": "ASTRAL-III", "astral4": "ASTRAL-IV", "asteroid": "Asteroid (random starts)",
         "asteroid_r0": "Asteroid (own start)", "astrid2p": "ASTRID-2", "astrid2": "released ASTRID-2",
         "njs": "NJ*", "bionjs": "BioNJ*", "mvrs": "MVR*", "ae": "AE", "mf": "MF", "tri": "triangle fill",
         "spfill": "SP-tree", "calfill": "Cal-tree", "cast_sp": "CAST-SP", "cast_cal": "CAST-Cal", "cast": "CAST",
         "astrid_sp": "SP-tree", "astrid_cal": "Cal-tree", "twostage": "single-start two-stage (2026-11-03)"}


def nrf(v):
    return None if v in (None, "FAIL") or not isinstance(v, dict) else v["nRF"]


# ---------- per-run tables: {key: {method: nRF}} ----------
def study_combination(ng):
    out = {}
    v2 = {r["run"]: r for r in L("njm_v2.json")} if ng == 200 else {}
    for r in L(f"njm_g{ng}.json"):
        if "score" not in r:
            continue
        k = f'{r["ils"]}_{r["rep"]}_{r["gt"]}_{r["cond"]}'
        s = {m: nrf(v) for m, v in r["score"].items()}
        if r["cond"] in ("full", "u2"):
            s["spfill"], s["cast_sp"] = s["calfill"], s["cast_cal"]
        if k in v2:
            for m in ("ae", "mf", "tri", "astrid2"):
                s[m] = nrf(v2[k]["score"].get(m))
        out[k] = s
    return out


def other_pattern(name):
    out = {}
    base = {"rand": "njm_random_studies.json", "frag": "njm_fragmentary.json"}[name]
    for r in L(base):
        k = f'{r["ils"]}_{r["rep"]}_{r["gt"]}_{r["cond"]}'
        out[k] = {m: nrf(r["score"].get(m)) for m in ("njs", "astral", "asteroid")}
        if name == "frag":
            out[k] |= {"spfill": nrf(r["score"].get("spfill")), "cast_sp": nrf(r["score"].get("cast_sp"))}
    for r in L(f"njm_{name}_extra.json"):
        out[r["run"]] |= {m: nrf(v) for m, v in r["score"].items()}
    if name == "rand":
        for r in L("njm_random_spfill.json"):
            out[r["run"]] |= {m: nrf(r["score"][m]) for m in ("spfill", "cast_sp")}
    for r in L("cal1_all.json"):
        if r["set"] == name:
            out[r["run"]] |= {"calfill": nrf(r["score"]["astrid_cal"]), "cast_cal": nrf(r["score"]["cast_cal"]),
                              "cast": nrf(r["score"]["cast"])}
    return out


def clade():
    out = {}
    for r in L("njm_clade.json"):
        k = f'{r["ils"]}_{r["rep"]}_{r["gt"]}_{r["variant"]}{r["level"]}'
        s = {m: nrf(v) for m, v in r["score"].items()}
        s["spfill"], s["calfill"] = s.pop("astrid_sp"), s.pop("astrid_cal")
        out[k] = s
    for r in L("njm_clade_extra.json"):
        out[r["run"]] |= {m: nrf(v) for m, v in r["score"].items()}
    return out


# ---------- statistics ----------
def compare(rows, a, b, seed=1):
    d = [r[a] - r[b] for r in rows if r.get(a) is not None and r.get(b) is not None]
    if not d:
        return None
    rng = random.Random(seed)
    m = S.mean(d)
    bs = sorted(S.mean(rng.choices(d, k=len(d))) for _ in range(2000))
    obs, hits = abs(m), 0
    for _ in range(10000):
        if abs(sum(x if rng.random() < 0.5 else -x for x in d)) / len(d) >= obs - 1e-12:
            hits += 1
    return {"first": a, "second": b, "n": len(d), "mean": round(m, 4), "ci": [round(bs[50], 4), round(bs[1949], 4)],
            "W": sum(x < -1e-9 for x in d), "T": sum(abs(x) <= 1e-9 for x in d), "L": sum(x > 1e-9 for x in d),
            "p": (hits + 1) / 10001}


def holm(results):
    res = sorted((r for r in results if r), key=lambda r: r["p"])
    k, run = len(res), 0.0
    for i, r in enumerate(res):
        run = max(run, min(1.0, (k - i) * r["p"]))
        r["p_holm"] = round(run, 5)
    return results


def means(table, conds_of, methods):
    out = {}
    for cond, keys in conds_of.items():
        out[cond] = {}
        for m in methods:
            v = [table[k].get(m) for k in keys]
            ok = [x for x in v if x is not None]
            out[cond][m] = {"mean": round(S.mean(ok), 4) if ok else None, "fail": len(v) - len(ok)}
    return out


def by_cond(table, gt=None):
    g = {}
    for k in table:
        ils, rep, t, cond = k.split("_")
        if gt is None or t == gt:
            g.setdefault(cond, []).append(k)
    return g


def astral2():
    """ASTRAL-II 201-taxon family (astral2_cast_v2.json: high ILS from astral2_cast.json, low ILS rerun with the Dryad full-length gene trees, 2026-11-30); complete matrices run one start, so SP = Cal there."""
    A = L("astral2_cast_v2.json")

    def conv(r):
        t = {m: nrf(v) for m, v in r["score"].items()}
        for sp, cal in (("cast_sp", "cast_cal"), ("astrid_sp", "astrid_cal")):
            if t[sp] is None:
                t[sp] = t[cal]
        return t
    res = []
    for ils in ("high", "low", "both"):
        rows = [conv(r) for r in A if (ils == "both" or r["ils"] == ils) and r["cond"] in ("c2", "c4", "c8")]
        for a, b in (("cast", "astral"), ("cast", "astral4"), ("cast", "astrid_sp"), ("cast", "astrid_cal"),
                     ("cast_sp", "cast_cal"), ("cast", "cast_sp")):
            res.append(compare(rows, a, b) | {"ils": ils})
    return holm(res)


def main():
    out, md = {}, ["# Report statistics (report_stats.py)", ""]
    SC_METHODS = ["astral", "astral4", "asteroid", "asteroid_r0", "astrid2", "astrid2p", "njs", "bionjs", "mvrs", "ae",
                  "mf", "tri", "spfill", "calfill", "cast_sp", "cast_cal", "cast"]
    sc = {ng: study_combination(ng) for ng in (200, 500, 1000)}
    # mean tables
    out["means_sc"] = {f"{ng}/{gt}": means(sc[ng], by_cond(sc[ng], gt), SC_METHODS) for ng in sc for gt in ("est", "true")}
    struct = lambda t: [t[k] for k in t if k.split("_")[3] in ("c2", "c4", "c8")]
    # family 1: study combination, 200 genes, c2-c8 pooled
    rows = struct(sc[200])
    f1 = [compare(rows, "cast", m) for m in ("astral", "astral4", "asteroid", "asteroid_r0", "spfill", "calfill")]
    f1 += [compare(rows, f, m) for f in ("spfill", "calfill") for m in ("astrid2p", "njs", "bionjs", "mvrs", "ae", "mf", "tri")]
    f1 += [compare(rows, "cast_sp", "cast_cal"), compare(rows, "astral4", "astral")]
    out["f1_sc200"] = holm(f1)
    # H1b gaps (not tested; reported as mean differences)
    gaps = {}
    for cond in ("full", "u2", "c2", "c4", "c8"):
        rs = [sc[200][k] for k in sc[200] if k.split("_")[3] == cond]
        gaps[cond] = {m: round(S.mean(r[m] - r["astral"] for r in rs if r.get(m) is not None), 4)
                      for m in ("astrid2p", "calfill", "cast")}
    out["gaps_vs_astral_200"] = gaps
    # error increase with c (H1a)
    inc = {}
    for m in ("astral", "cast", "astrid2p", "calfill", "spfill", "njs", "asteroid"):
        inc[m] = {}
        for a, b in (("c2", "c4"), ("c4", "c8")):
            pa = {k.rsplit("_", 1)[0]: r for k, r in sc[200].items() if k.endswith(a)}
            pb = {k.rsplit("_", 1)[0]: r for k, r in sc[200].items() if k.endswith(b)}
            d = [pb[k][m] - pa[k][m] for k in pa if pa[k].get(m) is not None and pb[k].get(m) is not None]
            inc[m][f"{b}-{a}"] = round(S.mean(d), 4)
    out["increase_with_c_200"] = inc
    # family 2: number of genes, CAST - ASTRAL-III per NG, gene-tree type and c; plus pooled per NG
    f2 = []
    for ng in (200, 500, 1000):
        for gt in ("est", "true"):
            for cond in ("c2", "c4", "c8"):
                rs = [sc[ng][k] for k in sc[ng] if k.split("_")[2] == gt and k.split("_")[3] == cond]
                c = compare(rs, "cast", "astral")
                f2.append(c | {"ngenes": ng, "gt": gt, "cond": cond})
        c = compare(struct(sc[ng]), "cast", "astral")
        f2.append(c | {"ngenes": ng, "gt": "both", "cond": "c2-c8"})
    out["f2_genes"] = holm(f2)
    # family 3: other patterns, CAST against every other method per pattern; CAST-SP - CAST-Cal
    pats = {"rand": other_pattern("rand"), "frag": other_pattern("frag"), "clade": clade()}
    out["means_other"] = {}
    f3 = []
    OTHERS = ["astral", "astral4", "asteroid", "asteroid_r0", "astrid2p", "njs", "bionjs", "mvrs", "ae", "mf", "tri",
              "spfill", "calfill"]
    for p, t in pats.items():
        groups = {}
        for k in t:
            cond = k.split("_")[3]
            grp = cond.rstrip("0123456789") if p == "clade" else cond  # clade: B, O, OB pooled over levels
            groups.setdefault(grp, []).append(k)
        out["means_other"][p] = {g: means(t, {g: ks}, OTHERS + ["cast_sp", "cast_cal", "cast"])[g] for g, ks in groups.items()}
        for g, ks in groups.items():
            rs = [t[k] for k in ks]
            f3 += [compare(rs, "cast", m) | {"pattern": p, "group": g} for m in OTHERS if compare(rs, "cast", m)]
            f3.append(compare(rs, "cast_sp", "cast_cal") | {"pattern": p, "group": g})
    out["f3_other"] = holm(f3)
    out["f4_astral2"] = astral2()
    json.dump(out, open(f"{R}/report_stats.json", "w"), indent=1)
    fmt = lambda c: (f'{NAMES[c["first"]]} − {NAMES[c["second"]]}: {c["mean"]:+.3f} [{c["ci"][0]:+.3f}, {c["ci"][1]:+.3f}] '
                     f'n={c["n"]} W/T/L {c["W"]}/{c["T"]}/{c["L"]} p_holm={c["p_holm"]:.4f}')
    md += ["## Family 1: study combination, 200 genes, c2-c8 pooled", ""] + [f"- {fmt(c)}" for c in f1 if c]
    md += ["", "## Gaps to ASTRAL-III (mean nRF difference), 200 genes", "", json.dumps(gaps)]
    md += ["", "## Increase with c, 200 genes", "", json.dumps(inc)]
    md += ["", "## Family 2: CAST − ASTRAL-III by number of genes", ""]
    md += [f'- {c["ngenes"]} {c["gt"]} {c["cond"]}: {fmt(c)}' for c in f2]
    md += ["", "## Family 3: other patterns", ""] + [f'- {c["pattern"]} {c["group"]}: {fmt(c)}' for c in f3]
    md += ["", "## Family 4: ASTRAL-II", ""] + [f'- {c["ils"]}: {fmt(c)}' for c in out["f4_astral2"]]
    open(f"{R}/report_stats.md", "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
