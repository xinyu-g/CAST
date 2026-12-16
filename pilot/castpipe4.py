"""castpipe4 (2026-12-14): castpipe3 with a quartet-based arbitration (screen_GATE3). Gene trees only.
Stages as castpipe3 (new CAST -> gate_pre -> FRI on S = flagged taxa with <= m0 genes), then the arbitration between the FRI tree and the
CAST tree uses a sampled quartet score: for each re-placed taxon x and each gene g holding x, K quartets {x,a,b,c} (a,b,c in g) are sampled
(seeded), the gene tree's resolved topology is compared with the topology the CAST tree and the FRI tree give. RULE["mode"]:
  dS   : castpipe3's split-agreement rule (kept for comparison)
  q    : FRI tree iff (Qf - Qc) / Nres > thr   (whole-tree quartet score restricted to quartets with a re-placed taxon)
  qn   : FRI tree iff mean over re-placed taxa of (Qf_x - Qc_x) / Nres_x > thr   (normalised by the quartets per fragment)
  hyb  : per fragment: keep the CAST edge unless (Qf_x - Qc_x) / Nres_x > thr; tree built on the backbone with FRI order key.
  hp3  : (the frozen rule of screen_GATE3) per fragment: take the FRI edge only if its P3 split-agreement score exceeds the score of the CAST
         edge by more than thr (= 0, i.e. strictly), else keep the CAST edge; the hybrid tree is the output iff its split-agreement score
         (agree_scores, as castpipe3) exceeds that of the CAST tree by more than dthr (= 1), else the CAST tree.
python castpipe4.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height 10M|500K] [--cast-tree FILE] [--c2] [--explore]
--c2 (report only): also store castpipe2's tree. --report3 (report only): also store dS3, castpipe3's statistic, and the FRI tree. --explore (design only): store the quartet statistics and every hybrid tree."""
import os, sys, json, random, shutil, zlib
import numpy as np
import castpipe as CP
import fri_fast as FF

RULE = {"nfmin": 20, "m0": 8, "mode": "hp3", "thr": 0.0, "dthr": 1.0, "K": 1500}
HYB_THR = [0.0, 0.01, 0.02, 0.04, 0.08]


def set_rule(**kw):
    RULE.update(kw)


def fri4(genes, cast_nw, name, bl_genes=None, F_sel=None, feats=False):
    import screen_FRI as FR
    from screen_FBL import splits_restricted, restrict, attach_edge
    from screen_FPL import Backbone, pick, build_tree
    lines = [l.strip() for l in open(genes) if l.strip()]
    labs = sorted(set().union(*[frozenset(CP.TOK.findall(l)) for l in lines]))
    idx = {x: i for i, x in enumerate(labs)}
    n, G = len(labs), len(lines)
    gsets, gmasks = [], []
    for l in lines:
        mg, Lg = FF.node_masks(FF.ptree(l), idx)
        gsets.append(Lg); gmasks.append(mg)
    cnt = np.array([sum((L >> i) & 1 for L in gsets) for i in range(n)])
    F = [i for i in range(n) if cnt[i] < CP.THRESH * G] if F_sel is None else [idx[t] for t in F_sel]
    full = (1 << n) - 1
    Fm = sum(1 << x for x in F)
    Bm = full ^ Fm
    r0 = (Bm & -Bm).bit_length() - 1
    Bm_nr = Bm & ~(1 << r0)
    C = FF.rclades(cast_nw, idx, r0)
    Bl = [i for i in range(n) if (Bm >> i) & 1]
    bb = Backbone(restrict(C, Bm_nr), n)
    Sub = bb.sub
    Strict = Sub & ~np.eye(bb.K, dtype=bool)
    genes_of = {x: [g for g in range(G) if (gsets[g] >> x) & 1] for x in F}
    sc = np.zeros((len(F), bb.K))
    place_fri, fi_i = {}, np.zeros(len(F), int)
    cast_i = np.full(len(F), -1)
    for j, x in enumerate(F):
        sc[j] = FR.p3_fast(bb, x, genes_of[x], gsets, gmasks, Bm, Sub, Strict)
        k = pick(sc[j], random.Random(f"fpl-{name}-P3-cast-{x}"), larger=True)
        place_fri[x], fi_i[j] = bb.cl[k], k
        try:
            cast_i[j] = bb.pos.get(attach_edge(C, x, Bm_nr), -1)
        except Exception:
            cast_i[j] = -1
    srcT = None
    if bl_genes:
        src = [l for l in open(bl_genes) if l.strip()]
        cand = [FF.ptree(s) for s in src[:G]]
        ok = len(src) >= G
        if ok:
            for g in range(G):
                ms, _ = FF.node_masks(cand[g], idx)
                if splits_restricted(ms, gsets[g]) != splits_restricted(gmasks[g], gsets[g]):
                    ok = False
                    break
        srcT = cand if ok else FR.matched_sources(lines, src, idx)
    Pg = {}
    if srcT is not None:
        for x in F:
            for g in genes_of[x]:
                if g not in Pg and srcT[g] is not None:
                    D = FF.patristic(srcT[g], idx, n)
                    pres = [i for i in range(n) if (gsets[g] >> i) & 1]
                    sub = D[np.ix_(pres, pres)]
                    Pg[g] = (D, sub[np.triu_indices(len(pres), 1)].mean())
    cache = {}

    def sfbl(x, c):
        if (x, c) in cache:
            return cache[x, c]
        vals = []
        for g in genes_of[x]:
            if g not in Pg:
                continue
            D, norm = Pg[g]
            if not norm > 0:
                continue
            Xs = [i for i in Bl if (c >> i) & 1 and (gsets[g] >> i) & 1]
            Ys = [i for i in Bl if not (c >> i) & 1 and (gsets[g] >> i) & 1]
            if Xs and Ys:
                vals.append((D[x, Xs].mean() - D[x, Ys].mean()) / norm)
        cache[x, c] = float(np.median(vals)) if vals else None
        return cache[x, c]
    okey = lambda x, c: (sfbl(x, c) is None, sfbl(x, c) or 0.0, labs[x])
    Cf = CP_build(bb, place_fri, okey, F, Bm_nr, build_tree)
    return {"tree": CP.to_newick(Cf, labs, r0, full ^ (1 << r0), FF.pc), "taxa": labs, "F": F, "r0": r0, "bb": bb, "sc": sc,
            "fi_i": fi_i, "cast_i": cast_i, "M": np.array([len(genes_of[x]) for x in F]), "n": n, "G": G, "C": C, "Bm_nr": Bm_nr,
            "idx": idx, "gsets": gsets, "gmasks": gmasks, "Fall": F, "okey": okey, "place_fri": place_fri, "build_tree": build_tree}




def CP_build(bb, place, okey, F, Bm_nr, build_tree):
    return build_tree(bb, place, okey, F, Bm_nr)


def _dmat(masks, n):
    """LCA-depth matrix (number of non-root clades holding both taxa) of a rooted tree given its non-root clade masks."""
    nb = (n + 7) // 8
    M = np.zeros((len(masks), n), dtype=np.int32)
    for i, m in enumerate(masks):
        M[i] = np.unpackbits(np.frombuffer(m.to_bytes(nb, "little"), dtype=np.uint8), bitorder="little")[:n]
    return M.T @ M


def _top(D, q):
    """Resolved quartet topology (0,1,2) of rows q = (x,a,b,c) from LCA depths, -1 if tied."""
    x, a, b, c = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    s = np.stack([D[x, a] + D[b, c], D[x, b] + D[a, c], D[x, c] + D[a, b]], 1)
    mx = s.max(1)
    t = s.argmax(1)
    t[(s == mx[:, None]).sum(1) > 1] = -1
    return t


def qstats(R, newicks, seed, K):
    """Sampled quartet agreement of each tree with the gene trees, per re-placed taxon: returns {x: [res, agree_tree0, agree_tree1, ...]}."""
    idx, n = R["idx"], R["n"]
    Dt = [_dmat(FF.node_masks(FF.ptree(t), idx)[0], n) for t in newicks]
    out = {x: np.zeros(1 + len(newicks)) for x in R["Fall"]}
    Dg = {}
    for x in R["Fall"]:
        for g, Lg in enumerate(R["gsets"]):
            if not (Lg >> x) & 1:
                continue
            T = [i for i in range(n) if (Lg >> i) & 1 and i != x]
            if len(T) < 3:
                continue
            if g not in Dg:
                Dg[g] = _dmat(R["gmasks"][g], n)
            rng = np.random.default_rng(zlib.crc32(f"{seed}-q-{x}-{g}".encode()))
            tr = rng.integers(len(T), size=(3 * K, 3))
            tr = tr[(tr[:, 0] != tr[:, 1]) & (tr[:, 0] != tr[:, 2]) & (tr[:, 1] != tr[:, 2])][:K]
            Tn = np.array(T)
            q = np.concatenate([np.full((len(tr), 1), x), Tn[tr]], 1)
            tg = _top(Dg[g], q)
            ok = tg >= 0
            out[x][0] += ok.sum()
            for k, D in enumerate(Dt):
                out[x][1 + k] += (ok & (_top(D, q) == tg)).sum()
    return out


def hybrid_tree(R, qs, thr):
    """Per fragment: FRI edge iff its normalised quartet gain over the CAST position exceeds thr (or the CAST edge is not a backbone edge)."""
    bb = R["bb"]
    place = dict(R["place_fri"])
    nkeep = 0
    for j, x in enumerate(R["F"]):
        ci = R["cast_i"][j]
        if ci < 0 or ci == R["fi_i"][j]:
            continue
        res, ac, af = qs[x]
        if not (res > 0 and (af - ac) / res > thr + 1e-12):
            place[x] = bb.cl[ci]
            nkeep += 1
    Cf = R["build_tree"](bb, place, R["okey"], R["F"], R["Bm_nr"])
    full = (1 << R["n"]) - 1
    return CP.to_newick(Cf, R["taxa"], R["r0"], full ^ (1 << R["r0"]), FF.pc), nkeep


P3_THR = [0, 1, 2, 3, 5, 8]


def hybrid_p3(R, thr):
    """Per fragment: the FRI edge iff its P3 margin over the CAST edge (split-agreement count of the fragment's own genes, normalised by nothing)
    exceeds thr; otherwise the CAST edge (when it is a backbone edge). Order key as FRI."""
    bb = R["bb"]
    place = dict(R["place_fri"])
    nkeep = 0
    for j, x in enumerate(R["F"]):
        ci = R["cast_i"][j]
        if ci < 0 or ci == R["fi_i"][j]:
            continue
        if not R["sc"][j][R["fi_i"][j]] - R["sc"][j][ci] > thr + 1e-9:
            place[x] = bb.cl[ci]
            nkeep += 1
    Cf = R["build_tree"](bb, place, R["okey"], R["F"], R["Bm_nr"])
    full = (1 << R["n"]) - 1
    return CP.to_newick(Cf, R["taxa"], R["r0"], full ^ (1 << R["r0"]), FF.pc), nkeep


def agree_scores(R, newicks):
    """castpipe3's split-agreement score (mode dS)."""
    from screen_FPL import gene_split_set
    idx = R["idx"]
    Fm = 0
    for x in R["Fall"]:
        Fm |= 1 << x
    tm = [FF.node_masks(FF.ptree(t), idx)[0] for t in newicks]
    out = np.zeros(len(newicks))
    for g, Lg in enumerate(R["gsets"]):
        if not Lg & Fm:
            continue
        rg = (Lg & -Lg).bit_length() - 1
        Gs = gene_split_set(R["gmasks"][g], Lg, rg)
        for k, m in enumerate(tm):
            out[k] += len(Gs & gene_split_set(m, Lg, rg))
    return out


def gate_pre(path, r=None):
    r = r or RULE
    det = CP.detector(path)
    gs = CP.taxa_sets(path)
    G = len(gs)
    cnt = {t: sum(t in g for g in gs) for t in det["taxa"]}
    F = [t for t in det["taxa"] if cnt[t] < CP.THRESH * G]
    S = [t for t in F if cnt[t] <= r["m0"]]
    return {"det": det, "F": F, "S": S, "fire": bool(det["fire"] and det["nF"] >= r["nfmin"] and S)}


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None, rule=None, c2=False, explore=False, report3=False):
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
        gp = gate_pre(genes, r)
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
            R = fri4(genes, cast_nw, seed, bl_genes, F_sel=None if full else gp["S"])
            if full:
                res["tree_all"] = R["tree"]
            res["tree_fri"] = R["tree"]
            mode = r["mode"]
            if explore or mode in ("q", "qn", "hyb"):
                qs = qstats(R, [cast_nw, R["tree"]], seed, r["K"])
                tot = np.sum([v for v in qs.values()], axis=0)
                res["Nres"], res["Qc"], res["Qf"] = float(tot[0]), float(tot[1]), float(tot[2])
                res["frag"] = [{"x": R["taxa"][x], "M": int(R["M"][j]), "res": float(qs[x][0]), "ac": float(qs[x][1]), "af": float(qs[x][2]),
                                "same": bool(R["cast_i"][j] == R["fi_i"][j])} for j, x in enumerate(R["F"])]
            if explore or mode == "dS":
                sc_c, sc_f = agree_scores(R, [cast_nw, R["tree"]])
                res["dS"] = float(sc_f - sc_c)
            if explore:
                res["margin"] = {R["taxa"][x]: [float(R["sc"][j][R["fi_i"][j]]), float(R["sc"][j][R["cast_i"][j]]) if R["cast_i"][j] >= 0 else None] for j, x in enumerate(R["F"])}
                res["hp3"] = {}
                for th in P3_THR:
                    tt, nk = hybrid_p3(R, th)
                    a = agree_scores(R, [cast_nw, tt])
                    res["hp3"][str(th)] = [tt, float(a[1] - a[0]), nk]
                res["hyb"] = {}
                for th in HYB_THR:
                    res["hyb"][str(th)] = hybrid_tree(R, qs, th)[0]
            if mode == "hp3":
                tt, nk = hybrid_p3(R, r["thr"])
                a = agree_scores(R, [cast_nw, tt])
                res["dS_h"] = float(a[1] - a[0])
                use = False
                if res["dS_h"] > r["dthr"]:
                    tree = tt.strip()
                    res["nswitch"] = len(R["F"]) - nk
            elif mode == "dS":
                use = res["dS"] > r["thr"]
            elif mode == "q":
                use = res["Nres"] > 0 and (res["Qf"] - res["Qc"]) / res["Nres"] > r["thr"]
            elif mode == "qn":
                v = [(f["af"] - f["ac"]) / f["res"] for f in res["frag"] if f["res"] > 0]
                use = bool(v) and float(np.mean(v)) > r["thr"]
            else:
                tree, nk = hybrid_tree(R, qs, r["thr"])
                tree = tree.strip()
                use = False
                res["nswitch"] = len(R["F"]) - nk
            if mode != "hyb" and use:
                tree = R["tree"]
                res["nswitch"] = len(gp["S"])
    if report3 and "tree_fri" in res:
        if "dS" in res:
            res["dS3"] = res["dS"]
        else:
            with ac.stage("x_dS"):
                a = agree_scores(R, [cast_nw, res["tree_fri"]])
                res["dS3"] = float(a[1] - a[0])
    if c2 and det["fire"] and "tree_all" not in res:
        with ac.stage("x_c2"):
            res["tree_all"] = fri4(genes, cast_nw, seed, bl_genes)["tree"]
    open(f"{prefix}.pipe.tre", "w").write(tree.strip() + "\n")
    res["fired"] = res["nswitch"] > 0
    res["cpu"] = dict(ac.rows)
    json.dump(res, open(f"{prefix}.pipe.json", "w"))
    return f"{prefix}.pipe.tre", res


def main(argv):
    args, opt = list(argv), {}
    for flag in ("--seed", "--bl-genes", "--height", "--cast-tree", "--mode", "--thr"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    c2 = "--c2" in args
    ex = "--explore" in args
    r3 = "--report3" in args
    args = [a for a in args if a not in ("--c2", "--explore", "--report3")]
    if len(args) != 2:
        sys.exit(__doc__)
    if "--mode" in opt:
        RULE["mode"] = opt["--mode"]
    if "--thr" in opt:
        RULE["thr"] = float(opt["--thr"])
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), height=opt.get("--height", "10M"),
              cast_tree=opt.get("--cast-tree"), c2=c2, explore=ex, report3=r3)[0])


if __name__ == "__main__":
    main(sys.argv[1:])
