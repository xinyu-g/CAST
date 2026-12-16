"""castpipe7 (2026-12-15, screen_GATE6): combined gate. Fires when castpipe4's gate OR castpipe6's gate fires. Gene trees only. castpipe4/5/6 are imported, not edited.
Stages: (1) new CAST tree, computed once (castpipe.NC.run, backend lowmem; or --cast-tree FILE).
        (2) G4 = castpipe4.gate_pre(genes, castpipe4.RULE)["fire"]            (detector fires, nfmin 20, S = flagged taxa with <= 8 gene lines not empty)
            G6 = castpipe5.gate_pre(RULE5)["fire"] AND DISC <= castpipe6.TAU   (castpipe6's gate: castpipe5 gate, no m0 cutoff, DISC = mean nRF of 400 random gene-tree pairs)
OUTPUT RULE (fixed before any test row):
  G4 fires (alone or together with G6)  -> castpipe4's output exactly (castpipe4.run on the same CAST tree: hybrid P3 per fragment, m0 8, accepted iff dS_h > 1, else the CAST tree
                                           byte for byte). When both gates fire, castpipe4's output is taken because castpipe4 is the adopted method; its arbitration result
                                           (including "keep the CAST tree") is final and castpipe6 is not consulted.
  only G6 fires                          -> castpipe6's output exactly (castpipe5 logic: hybrid with kappa 0, no m0 cutoff, accepted iff dS_h > 1, else the CAST tree).
  neither                                -> the new CAST tree byte for byte.
python castpipe7.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
Writes <prefix>.pipe.tre and <prefix>.pipe.json (fields: g4, g6, branch in {cast, cp4, cp6}, nswitch, disc, cpu)."""
import os, sys, json, shutil
import castpipe as CP
import castpipe4 as C4
import castpipe5 as C5
import castpipe6 as C6


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None):
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    ac = CP.Acct()
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = CP.NC.run(genes, prefix, seed=seed, profile=True, backend="lowmem")
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    with ac.stage("b_gate"):
        g4 = bool(C4.gate_pre(genes, C4.RULE)["fire"])
        gp5 = C4.gate_pre(genes, C5.RULE)
        d, npu = C6.disc(genes)
        g6 = bool(gp5["fire"]) and d is not None and d <= C6.TAU
    res = {"seed": seed, "g4": g4, "g5pre": bool(gp5["fire"]), "g6": g6, "disc": d, "npairs": npu, "tau": C6.TAU}
    pre = f"{prefix}.sub"
    if g4:
        tree, r = C4.run(genes, pre, seed=seed, bl_genes=bl_genes, height=height, cast_tree=final)
        res["branch"], res["dS_h"], res["nswitch"] = "cp4", r.get("dS_h"), r["nswitch"]
        res["sub_cpu"] = r["cpu"]
    elif g6:
        tree, r = C6.run(genes, pre, seed=seed, bl_genes=bl_genes, height=height, cast_tree=final)
        res["branch"], res["dS_h"], res["nswitch"] = "cp6", r.get("dS_h"), r["nswitch"]
        res["sub_cpu"] = r["cpu"]
    else:
        res["branch"], res["nswitch"] = "cast", 0
        tree = final
    out_tree = open(tree).read().strip()
    open(f"{prefix}.pipe.tre", "w").write(out_tree + "\n")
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
    if len(args) != 2:
        sys.exit(__doc__)
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), height=opt.get("--height", "10M"), cast_tree=opt.get("--cast-tree"))[0])


if __name__ == "__main__":
    main(sys.argv[1:])
