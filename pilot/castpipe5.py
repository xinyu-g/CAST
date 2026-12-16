"""castpipe5 (2026-12-14, screen_GATE4): castpipe4 with the absolute cutoff m0 = 8 replaced. Gene trees only.
Stages as castpipe4 (new CAST -> gate_pre -> FRI on S -> per-fragment choice -> whole-tree arbitration), with three changes, all in RULE:
  m0     the maximum gene count of a re-placed fragment (castpipe4: 8; here 10**9 = no absolute cutoff; the flag F (< 5 percent of the gene lines) stays);
  kappa  per-fragment margin that grows with the gene count: x takes the FRI edge iff P3(FRI edge) - P3(CAST edge) > kappa * max(0, M_x - mref),
         M_x = number of gene lines holding x, mref = 8 (so for M_x <= 8 the rule is castpipe4's: strict margin > 0);
  d0, d1 arbitration: the hybrid tree is the output iff dS_h > d0 + d1 * sum(max(0, M_x - mref) over the re-placed fragments), else the CAST tree byte for byte
         (castpipe4: d0 = 1, d1 = 0).
python castpipe5.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height 10M|500K] [--cast-tree FILE] [--explore]
--explore (design only): store the hybrid tree, dS_h and kept count for every kappa in KAPPAS, the always-FRI tree and its dS, and the per-fragment margins."""
import os, sys, json, shutil
import numpy as np
import castpipe as CP
import fri_fast as FF
import castpipe4 as C4

RULE = {"nfmin": 20, "m0": 10 ** 9, "mref": 8, "kappa": 0.0, "d0": 1.0, "d1": 0.0}
KAPPAS = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]


def hybrid_k(R, kappa, mref):
    """Per fragment: FRI edge iff margin > kappa * max(0, M - mref) (strict); otherwise the CAST edge (when it is a backbone edge)."""
    bb = R["bb"]
    place = dict(R["place_fri"])
    nkeep = 0
    for j, x in enumerate(R["F"]):
        ci = R["cast_i"][j]
        if ci < 0 or ci == R["fi_i"][j]:
            continue
        thr = kappa * max(0, int(R["M"][j]) - mref)
        if not R["sc"][j][R["fi_i"][j]] - R["sc"][j][ci] > thr + 1e-9:
            place[x] = bb.cl[ci]
            nkeep += 1
    Cf = R["build_tree"](bb, place, R["okey"], R["F"], R["Bm_nr"])
    full = (1 << R["n"]) - 1
    return CP.to_newick(Cf, R["taxa"], R["r0"], full ^ (1 << R["r0"]), FF.pc), nkeep


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None, rule=None, explore=False):
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    ac = CP.Acct()
    res = {"seed": seed}
    r = rule or RULE
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = CP.NC.run(genes, prefix, seed=seed, profile=True, backend="lowmem")
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    cast_nw = open(final).read()
    with ac.stage("b_detector"):
        gp = C4.gate_pre(genes, r)
    det = gp["det"]
    res["detector"] = {k: det[k] for k in ("G", "n", "nF", "D1", "D2", "fire")}
    res["fired_old"] = bool(det["fire"])
    res["gate_pre"] = gp["fire"]
    res["nS"] = len(gp["S"])
    tree = cast_nw.strip()
    res["nswitch"] = 0
    if gp["fire"]:
        with ac.stage("b_fri"):
            full = len(gp["S"]) == len(gp["F"])
            R = C4.fri4(genes, cast_nw, seed, bl_genes, F_sel=None if full else gp["S"])
            res["tree_fri"] = R["tree"]
            sumM = int(np.sum(R["M"]))
            res["sumM"] = sumM
            res["Mmed"] = float(np.median(R["M"]))
            res["Mmax"] = int(np.max(R["M"]))
            if explore:
                a = C4.agree_scores(R, [cast_nw, R["tree"]])
                res["dS_fri"] = float(a[1] - a[0])
                res["margin"] = [[int(R["M"][j]), float(R["sc"][j][R["fi_i"][j]]),
                                  float(R["sc"][j][R["cast_i"][j]]) if R["cast_i"][j] >= 0 else None, bool(R["cast_i"][j] == R["fi_i"][j])]
                                 for j in range(len(R["F"]))]
                res["hk"] = {}
                for k in KAPPAS:
                    tt, nk = hybrid_k(R, k, r["mref"])
                    a = C4.agree_scores(R, [cast_nw, tt])
                    res["hk"][str(k)] = [tt, float(a[1] - a[0]), nk]
            else:
                tt, nk = hybrid_k(R, r["kappa"], r["mref"])
                a = C4.agree_scores(R, [cast_nw, tt])
                res["dS_h"] = float(a[1] - a[0])
                sumMx = int(sum(max(0, int(m) - r["mref"]) for m in R["M"]))
                if res["dS_h"] > r["d0"] + r["d1"] * sumMx:
                    tree = tt.strip()
                    res["nswitch"] = len(R["F"]) - nk
    open(f"{prefix}.pipe.tre", "w").write(tree.strip() + "\n")
    res["fired"] = res["nswitch"] > 0
    res["cpu"] = dict(ac.rows)
    json.dump(res, open(f"{prefix}.pipe.json", "w"))
    return f"{prefix}.pipe.tre", res


def main(argv):
    args, opt = list(argv), {}
    for flag in ("--seed", "--bl-genes", "--height", "--cast-tree"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    ex = "--explore" in args
    args = [a for a in args if a != "--explore"]
    if len(args) != 2:
        sys.exit(__doc__)
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), height=opt.get("--height", "10M"),
              cast_tree=opt.get("--cast-tree"), explore=ex)[0])


if __name__ == "__main__":
    main(sys.argv[1:])
