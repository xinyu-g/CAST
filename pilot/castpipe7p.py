"""castpipe7p (2026-12-16): castpipe7f plus screened PARTIAL OUTPUTS. Gene trees only. castpipe7f, castpipe10 (imported for its f75 detector), castpipe4/5/6, fri_fast and the screen_* modules are imported, not edited.
Builds the screened partial outputs (PFRAG arm A, R2SUB) into the adopted pipeline, so failing patterns get a usable answer.
Objective: a method that works on all missing-data patterns; partial/uncertainty outputs count when reliable.

Always writes <prefix>.tree = castpipe7f's tree, byte for byte (castpipe7f.run is called unchanged; <prefix>.pipe.tre is its own copy).
Always writes <prefix>.partial.json (detector values, which output, newicks, placement sets, a plain-language reliability note). The detectors are cheap and read the gene trees only.

DETECTORS (rules fixed before the fresh test, screen_PART.py):
  FRAG  (f75-like fragment data) = castpipe10.suppress: nF / n >= .6 and B < 40 (B = taxa in >= .05 G genes, nF = the rest).
  R2    (two studies with few shared link taxa) = r2_flag/flag_feats.detect (copied below, sha256 of the source file 3ed552f6b66901d0c561ebbcedea7d3bff56a71958fa55d42431a2fbd3c25ff5) on the genes with >= 4 taxa,
        AND overlap |U1 & U2| <= 6 AND |U2 - U1| >= 5 (U1 = larger study union). r2 has 2 link taxa per direction, so the overlap is 4 minus dropout losses.
GATE (height / ILS proxy): DISC = castpipe7f's own discordance statistic (castpipe6.DISC, mean nRF of 400 random gene-tree pairs on common taxa, TAU = 0.786, the GATE5 cut: 10M est <= .714, 500K est >= .858).
  FRAG fired, DISC <= TAU : output "backbone_plus_placement_sets": backbone = castpipe7f tree restricted to the taxa in >= .05 G genes; for every other taxon the fewest backbone edges (in order of calibrated
          probability) whose probability sums to >= .90 (PFRAG arm A, calibration est|10M|f75: beta 1.7544331968002387, eps 0.0, fixed constants from results/full/PFRAG/design.pkl). Reliability "reliable (design reference)".
  FRAG fired, DISC >  TAU : output "backbone_only", reliability "warning": PFRAG/PSC5 measured backbone precision .759-.829 (nRF .17-.24) and set sizes of 30 percent of the backbone edges at 500K; no placement sets are given.
  R2 fired,   DISC <= TAU : output "subset_tree": the castpipe7f tree restricted to U1 (large study plus its link taxa; the taxa only in the small study are dropped) (R2SUB). Reliability "reliable (design reference)".
  R2 fired,   DISC >  TAU : output "withheld" (R2SUB held-out 500K precision .777 < .80): the json carries the detector values only.
  DISC None counts as DISC > TAU.
Non-plain Newick input (castpipe7f hands it to castpipe7) gets the main tree and no partial output.
python castpipe7p.py <genes.tre> <prefix> [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]
Writes <prefix>.tree, <prefix>.pipe.tre, <prefix>.pipe.json (castpipe7f fields), <prefix>.partial.json."""
import os, sys, re, json, hashlib
_P = os.environ.get("PILOT_DIR", os.path.dirname(os.path.abspath(__file__)))
if _P not in sys.path:
    sys.path.insert(0, _P)
import numpy as np
import castpipe as CP
import castpipe7f as C7F
import castpipe10 as C10
import castpipe6 as C6

TAU_P = 0.786                       # = castpipe6.TAU (asserted)
Q_SET = 0.90
BETA_P, EPS_P = 1.7544331968002387, 0.0      # PFRAG calibration est|10M|f75 (design reps 1-10)
R2_OVMAX, R2_DROPMIN = 6, 5
_RX = re.compile(r"[(,]\s*([^():,;\[\]\s]+)")        # screen_R2SUB gene taxon sets
assert C6.TAU == TAU_P


def r2_detect(sets):
    """copy of r2_flag/flag_feats.detect: two gene clusters, returns (c1, c2, U1, U2), U1 the larger union."""
    big = [g for g, s in sets.items() if len(s) >= 5]
    if not big:
        return None
    seed = max(big, key=lambda g: len(sets[g]))
    c1 = [g for g in big if len(sets[g] & sets[seed]) / len(sets[g]) >= 0.5]
    c1s = set(c1)
    c2 = [g for g in big if g not in c1s]
    if not c2:
        return None
    U1 = set().union(*[sets[g] for g in c1])
    U2 = set().union(*[sets[g] for g in c2])
    if len(U2) > len(U1):
        U1, U2, c1, c2 = U2, U1, c2, c1
    return c1, c2, U1, U2


def r2_detector(lines):
    gs = {g: set(_RX.findall(l)) for g, l in enumerate(lines)}
    allt = set().union(*gs.values()) if gs else set()
    sets = {g: s for g, s in gs.items() if len(s) >= 4}
    d = r2_detect(sets)
    if d is None:
        return {"fired": False, "base": False}, None
    c1, c2, U1, U2 = d
    ov, drop = len(U1 & U2), len(U2 - U1)
    fired = bool(ov <= R2_OVMAX and drop >= R2_DROPMIN)
    return {"fired": fired, "base": True, "nU1": len(U1), "nU2": len(U2), "overlap": ov, "n_dropped": len(allt - U1), "n_genes_c1": len(c1), "n_genes_c2": len(c2)}, (U1, allt)


def restrict_newick(nw, keep):
    import dendropy
    tr = dendropy.Tree.get(data=nw.strip(), schema="newick", rooting="force-unrooted", preserve_underscores=True)
    keep = set(keep)
    tr.retain_taxa_with_labels([l.taxon.label for l in tr.leaf_node_iter() if l.taxon.label in keep], suppress_unifurcations=True)
    return tr.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip().replace("\n", "")


def probs(sc, beta, eps):
    z = beta * sc
    z = z - z.max(1, keepdims=True)
    P = np.exp(z)
    P /= P.sum(1, keepdims=True)
    return (1 - eps) * P + eps / sc.shape[1]


def placement_sets(R, seed, q=Q_SET):
    """screen_PFRAG.sets_eval ordering: probability desc, then distance of the edge to the FRI edge, then a seeded draw (md5 of the seed name)."""
    P = probs(R["sc"], BETA_P, EPS_P)
    bb = R["bb"]
    rg = np.random.default_rng(int(hashlib.md5(seed.encode()).hexdigest()[:8], 16))
    out = []
    for j, x in enumerate(R["F"]):
        dfi = np.array([bb.edge_dist(R["place_fri"][x], e) for e in bb.cl])
        order = np.lexsort((rg.random(P.shape[1]), dfi, -P[j]))
        cum = np.cumsum(P[j][order])
        k = int(min(np.searchsorted(cum, q - 1e-12) + 1, P.shape[1]))
        out.append((x, [int(e) for e in order[:k]], [float(P[j][e]) for e in order[:k]], float(cum[k - 1])))
    return out


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None):
    seed = seed if seed is not None else os.path.basename(os.path.dirname(os.path.abspath(genes)))
    tf, res = C7F.run(genes, prefix, seed=seed, bl_genes=bl_genes, height=height, cast_tree=cast_tree)
    main_nw = open(tf).read()
    open(f"{prefix}.tree", "w").write(main_nw)
    part = {"version": "castpipe7p 2026-12-16", "seed": seed, "main_tree_sha256": hashlib.sha256(main_nw.encode()).hexdigest(), "branch": res.get("branch"),
            "tau": TAU_P, "disc": res.get("disc"), "outputs": []}
    lines = [l.strip() for l in open(genes) if l.strip()]
    if not C7F._plain(lines) or "disc" not in res:
        part["note"] = "input is not plain Newick (castpipe7 path): no partial output"
        json.dump(part, open(f"{prefix}.partial.json", "w"), indent=1)
        return f"{prefix}.tree", part
    disc = res["disc"]
    gate = bool(disc is not None and disc <= TAU_P)
    part["gate_pass"] = gate
    sup, info = C10.suppress(lines)
    frag = {"fired": bool(sup), "rule": f"nF/n >= {C10.FRAC10} and B < {C10.BMAX10}", **info}
    r2, r2x = r2_detector(lines)
    part["detectors"] = {"frag": frag, "r2": r2}
    # ---------------------------------------------------------------- fragment data
    if sup:
        taxa = sorted(set().union(*[frozenset(CP.TOK.findall(l)) for l in lines]))
        GN = C7F.Genes(lines, taxa)
        G = GN.G
        cnt = np.zeros(GN.n, int)
        for g in range(G):
            L = GN.get(g)[1]
            for i in range(GN.n):
                cnt[i] += (L >> i) & 1
        Bn = [taxa[i] for i in range(GN.n) if cnt[i] >= CP.THRESH * G]
        Fn = [taxa[i] for i in range(GN.n) if cnt[i] < CP.THRESH * G]
        o = {"kind": "frag", "backbone_taxa": Bn, "fragment_taxa": Fn, "backbone_newick": restrict_newick(main_nw, Bn)}
        if gate:
            R = C7F.fri4f(GN, main_nw, seed, None)
            sets = placement_sets(R, seed)
            bb = R["bb"]
            labs = R["taxa"]
            edges = [[labs[i] for i in range(GN.n) if (c >> i) & 1] for c in bb.cl]
            o.update(output="backbone_plus_placement_sets", reliability="reliable (design reference)", root_taxon=labs[R["r0"]],
                     stated_coverage=Q_SET, calibration={"beta": BETA_P, "eps": EPS_P, "cell": "est|10M|f75 (PFRAG design reps 1-10)"},
                     edges=edges,
                     fragments={labs[x]: {"n_edges": len(es), "edge_ids": es, "p": [round(p, 6) for p in ps], "mass": round(m, 6)} for x, es, ps, m in sets},
                     mean_set_size=float(np.mean([len(es) for _, es, _, _ in sets])) if sets else None, n_backbone_edges=bb.K,
                     note=("Fragment data detected, discordance low (10M-like). The backbone (taxa in >= 5 percent of the genes) is the main tree restricted to those taxa; each other taxon gets a set of backbone edges "
                           "(edge_ids index 'edges': the clade of backbone taxa below the edge, away from root_taxon) that holds its true attachment with stated probability .90. "
                           "Design reference (held-out 10M f75 est, 10 sets): backbone nRF 0.045, coverage 0.949, mean set 1.96 edges. The main tree (<prefix>.tree) places the fragments as a single edge each and misses the nRF 0.5 bar on this pattern."))
        else:
            o.update(output="backbone_only", reliability="warning",
                     note=("Fragment data detected but discordance is high (500K-like): backbone only, no placement sets. At 500K the backbone had precision 0.76 to 0.83 (nRF 0.17 to 0.24) and the .90 sets held 30 percent of the "
                           "backbone edges (PFRAG/PSC5), so neither is reported as reliable."))
        part["outputs"].append(o)
    # ---------------------------------------------------------------- r2 data
    if r2["fired"]:
        U1, allt = r2x
        o = {"kind": "r2", "kept_taxa": sorted(U1), "dropped_taxa": sorted(allt - U1)}
        if gate:
            o.update(output="subset_tree", reliability="reliable (design reference)", subset_newick=restrict_newick(main_nw, U1),
                     note=("Two studies with few shared taxa detected, discordance low (10M-like). The subset tree is the main tree restricted to the larger study plus its link taxa; the taxa only in the small study are dropped. "
                           "Design reference (held-out 10M est r2, 10 sets): precision 0.935 at resolution 0.683 (CI 0.900 to 0.965). The full tree stays the main tree."))
        else:
            o.update(output="withheld", reliability="none",
                     note="Two studies with few shared taxa detected but discordance is high (500K-like): the subset tree had precision 0.777 on held-out 500K sets, below the 0.80 rule, so it is withheld.")
        part["outputs"].append(o)
    part["note"] = "no detector fired: no partial output" if not part["outputs"] else "see outputs"
    json.dump(part, open(f"{prefix}.partial.json", "w"), indent=1)
    return f"{prefix}.tree", part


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
