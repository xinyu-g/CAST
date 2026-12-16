"""castpipe6 (2026-12-14, screen_GATE5): castpipe5 (FRI without the m0 cutoff) behind an ILS-aware discordance gate. Gene trees only.
Statistic DISC = mean normalized RF between random pairs of gene trees, each pair restricted to its common taxa (>= MINCOMMON of them):
   nRF(A,B) = |splits(A) symmetric-difference splits(B)| / (|splits(A)| + |splits(B)|), nontrivial splits of the restricted trees.
   NPAIRS pairs, drawn with random.Random(SEEDSTR) from the gene lines (same pairs on every machine). No CAST tree, no species tree, no labels.
Gate: castpipe5's gate (detector, nfmin, flagged set) AND DISC <= TAU. Not fired -> the new CAST tree byte for byte; fired -> castpipe5 logic exactly.
python castpipe6.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]   (--height is accepted and ignored: not used by the gate)
"""
import os, sys, re, json, random, shutil
import numpy as np
import castpipe as CP
import castpipe4 as C4
import castpipe5 as C5

TAU = 0.786          # GATE5 design: midpoint of 10M est max 0.714 and 500K est min 0.858 (results/full/GATE5/design_summary.txt); None = never gate
NPAIRS, MINCOMMON, SEEDSTR = 400, 15, "gate5-disc"
_TK = re.compile(r"\(|\)|,|[A-Za-z0-9_.]+(?::[-0-9.eE]+)?|;")


def clades(line, idx):
    """list of leaf bitmasks (global taxon index) of the internal nodes, plus the leaf mask."""
    st, out, tok = [[]], [], None
    for m in re.finditer(r"\(|\)|,|([A-Za-z0-9_]+)(?=[:,)])", line):
        s = m.group(0)
        if s == "(":
            st.append([])
        elif s == ")":
            c = st.pop()
            mk = 0
            for x in c:
                mk |= x
            out.append(mk)
            st[-1].append(mk)
        elif s == ",":
            pass
        else:
            st[-1].append(1 << idx.setdefault(m.group(1), len(idx)))
    full = 0
    for x in st[0]:
        full |= x
    return out, full


def splits(cl, C, low):
    k = bin(C).count("1")
    S = set()
    for c in cl:
        r = c & C
        n = bin(r).count("1")
        if n < 2 or n > k - 2:
            continue
        if r & low:
            r = C ^ r
        S.add(r)
    return S


def subsample(C, K, rng):
    bits = []
    while C:
        low = C & -C
        bits.append(low)
        C ^= low
    out = 0
    for b in rng.sample(bits, K):
        out |= b
    return out


def disc(path, npairs=NPAIRS, minc=MINCOMMON, seedstr=SEEDSTR, K=None):
    """returns (mean nRF over used pairs, number of pairs used). K: restrict each pair to K random common taxa (size-invariant variant; minc = K)."""
    lines = [l for l in open(path) if l.strip()]
    G = len(lines)
    if G < 2:
        return None, 0
    rng = random.Random(seedstr)
    pairs = [tuple(rng.sample(range(G), 2)) for _ in range(npairs)]
    need = sorted(set(i for p in pairs for i in p))
    idx, cache = {}, {}
    for i in need:
        cache[i] = clades(lines[i], idx)
    v = []
    for a, b in pairs:
        (ca, fa), (cb, fb) = cache[a], cache[b]
        C = fa & fb
        if bin(C).count("1") < (K or minc):
            continue
        if K:
            C = subsample(C, K, rng)
        low = C & -C
        A, B = splits(ca, C, low), splits(cb, C, low)
        d = len(A) + len(B)
        v.append(len(A ^ B) / d if d else 0.0)
    return (float(np.mean(v)) if v else None), len(v)


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None, tau=None):
    tau = TAU if tau is None else tau
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    ac = CP.Acct()
    with ac.stage("a_new_cast"):
        if cast_tree is None:
            final, out = CP.NC.run(genes, prefix, seed=seed, profile=True, backend="lowmem")
        else:
            shutil.copy(cast_tree, f"{prefix}.cast.tre")
            final = f"{prefix}.cast.tre"
    cast_nw = open(final).read()
    with ac.stage("b_gate"):
        gp = C4.gate_pre(genes, C5.RULE)
        d, npu = disc(genes)
    res = {"seed": seed, "gate_pre5": bool(gp["fire"]), "disc": d, "npairs": npu, "tau": tau, "nS": len(gp["S"]), "nF": gp["det"]["nF"]}
    fire = bool(gp["fire"]) and tau is not None and d is not None and d <= tau
    res["gate"] = fire
    tree, res["nswitch"] = cast_nw.strip(), 0
    if fire:
        with ac.stage("b_fri"):
            full = len(gp["S"]) == len(gp["F"])
            R = C4.fri4(genes, cast_nw, seed, bl_genes, F_sel=None if full else gp["S"])
            tt, nk = C5.hybrid_k(R, C5.RULE["kappa"], C5.RULE["mref"])
            a = C4.agree_scores(R, [cast_nw, tt])
            res["dS_h"] = float(a[1] - a[0])
            if res["dS_h"] > C5.RULE["d0"]:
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
    if len(args) != 2:
        sys.exit(__doc__)
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), cast_tree=opt.get("--cast-tree"))[0])


if __name__ == "__main__":
    main(sys.argv[1:])
