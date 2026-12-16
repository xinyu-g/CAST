"""castpipe10 (2026-12-16, screen_GATE10): castpipe7f with the FRI stage suppressed when the gene trees look like f75 (few backbone taxa, many fragments). Gene trees only.
Screened in screen_GATE10: NO-GO (retention .656 < .80); kept because castpipe7p imports its f75 detector.
Rule, fixed before any test row. From the gene file alone: G genes, taxa present in >= THRESH*G genes are the backbone (B of them), the rest are fragments (nF = n - B; THRESH as castpipe7f, castpipe.THRESH).
  SUPPRESS iff nF / n >= FRAC10 (= 0.6) AND B < BMAX10 (= 40).  Then the output is the new-CAST tree byte for byte (branch "cast_sup"); castpipe4's and castpipe6's gates are not consulted.
  Otherwise castpipe7f.run is called unchanged (same trees, same json fields).
Design values (GATE9 design sets, 101 taxa): f25 B 76 nF/n .25, f50 B 51 .50, f75 B 25 .75. Any B cut between 26 and 50 and any fraction between .51 and .74 give the same design result; 40 and .6 are the middles. 1000-taxon f75 sets
have B ~250, so castpipe6's gain there (-.03 at 10M) is outside the rule. The fraction guard keeps small-n data (n < ~65 with moderate fragmentation) out of the rule.
Files that are not plain Newick get the same decision from the same counts (CP.TOK) and, if suppressed, only the new-CAST stage.
python castpipe10.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
Writes <prefix>.pipe.tre and <prefix>.pipe.json (castpipe7f fields; suppressed sets: branch cast_sup, g4/g6 False, sup True)."""
import os, sys, json, shutil
_P = os.environ.get("PILOT_DIR", os.path.dirname(os.path.abspath(__file__)))
if _P not in sys.path:
    sys.path.insert(0, _P)
import castpipe as CP
import castpipe7f as C7F

FRAC10 = 0.6
BMAX10 = 40


def suppress(lines):
    gs = [frozenset(CP.TOK.findall(l)) for l in lines]
    G = len(gs)
    allt = set().union(*gs) if gs else set()
    n = len(allt)
    cnt = {t: sum(t in g for g in gs) for t in allt}
    nF = sum(1 for t in allt if cnt[t] < CP.THRESH * G)
    B = n - nF
    return bool(n and nF / n >= FRAC10 and B < BMAX10), {"n": n, "B": B, "nF": nF}


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None):
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    lines = [l.strip() for l in open(genes) if l.strip()]
    sup, info = suppress(lines)
    if not sup:
        t, res = C7F.run(genes, prefix, seed=seed, bl_genes=bl_genes, height=height, cast_tree=cast_tree)
        res.update(sup=False, **info)
        json.dump(res, open(f"{prefix}.pipe.json", "w"))
        return t, res
    ac = CP.Acct()
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = CP.NC.run(genes, prefix, seed=seed, profile=True, backend="lowmem")
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    res = {"seed": seed, "g4": False, "g5pre": False, "g6": False, "disc": None, "npairs": 0, "tau": None, "nswitch": 0,
           "branch": "cast_sup", "fired": False, "sup": True, **info}
    open(f"{prefix}.pipe.tre", "w").write(open(final).read().strip() + "\n")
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
