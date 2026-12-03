"""1000-taxon NJMerge pilot (2026-11-26): running time and a first look at accuracy before deciding on a full run.

Data: NJMerge 1000-taxon gene-tree tarballs (Illinois Data Bank doi:10.13012/B2IDB-1424746_V1), heights 10M and 500K,
first NG (default 1000) FastTree exon gene trees of each replicate. Pruning reuses the 101-taxon code unchanged:
  full   unpruned
  c<k>   onekp.presence (study combination: grid.cut_groups clades of >= 5 taxa, two outgroups per study from the
         nearest group, backbone of two taxa per group with 20% of the genes, dropout 0.1), seed njm-{ils}-{rep}-est-c{k}
  r<k>   njm_random_studies.random_presence (same group sizes, random taxa), seed njm-rand-{ils}-{rep}-est-r{k}
  u<k>   uniform control: onekp.uniform matched on taxon pairs to c<k> (same seed), seed njm-{ils}-{rep}-est-u{k}, as njm.py
  r<k>s  as r<k> (same seed, so the same random groups), but the backbone takes BB_SCALED (20) taxa per group instead
         of 2, so that the backbone covers about the same fraction of taxa as at 101 taxa (full run, 2026-11-27;
         with 2 per group every method was near 0.85-0.9 nRF at r4 in the pilot)
Methods:
  cast     two-start CAST exactly as cast.py (ASTRID-SP and one-round ASTRID-Cal, FastME NNI+SPR, Asteroid -t from each,
           higher Asteroid score wins, tie to Cal; one start on a complete matrix). The only change is that the average
           internode matrix D is computed from splits with one matrix product per gene tree (fast_D) instead of
           corrected.gene_matrices, whose per-pair Python loop and genes x n x n array do not scale to 1000 taxa.
  refine   study refinement (study_refine.refine, as cast.py --studies) on c<k> and r<k>
  astral   ASTRAL-III 5.7.8 (java -Xmx8g, as pilot.ASTRAL3; -Xmx is raised via ASTRAL_XMX if needed)
  astral4  ASTRAL-IV (astral4 -t 1, as astral4_run.py)                                   (full run, 2026-11-27)
  asteroid Asteroid -r 10 (random starting trees, as case_robust.py), one process          (full run, 2026-11-27)
nRF (and nFN/nFP) against the true species tree via metrics.fn_fp; nQD is skipped (C(1001,4) quartets).

Shared machine: nice 19; each worker is pinned to one core (CORES, default 24-27) so every method runs on one core;
a worker starts a dataset only when the 1-minute load leaves MIN_IDLE cores idle.

  python njm1000_pilot.py <dir with 1000tax-*gen-{10M,500K}/> [workers] [conds] [reps]
      ->  data/full/njm1000/<run>/row.json, results/full/pilot_1000tax.json
  env: NG (1000), NO_ASTRAL=1 (skip ASTRAL-III), ASTRAL_ONLY=<run,...> (ASTRAL-III only on these runs),
       METHODS (comma list of the slow baselines to run, default "astral,astral4,asteroid")
"""
import glob, json, os, random, re, shutil, subprocess, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
SRC = os.path.realpath(sys.argv[1])
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
CONDS = (sys.argv[3] if len(sys.argv) > 3 else "full,c4,c8,r4").split(",")
REPS = [int(x) for x in (sys.argv[4] if len(sys.argv) > 4 else "1,2").split(",")]
sys.argv = [sys.argv[0], SRC, "10", "est"]  # njm / onekp / njm_random_studies parse argv at import
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import dendropy
from multiprocessing import Pool, current_process
import onekp, metrics, cast, study_refine, grid, tree_free as tf, corrected as co
import njm_random_studies as nrs

NG = int(os.environ.get("NG", "1000"))
OUT = f"{HERE}/data/full/njm1000"
RES = f"{HERE}/results/full/pilot_1000tax.json"
CORES = [int(x) for x in os.environ.get("CORES", "24,25,26,27").split(",")]
MIN_IDLE = int(os.environ.get("MIN_IDLE", "6"))
ASTRAL_XMX = os.environ.get("ASTRAL_XMX", "8g")
ASTRAL_JAR = f"{sys.prefix}/share/astral-tree-5.7.8-1/astral.5.7.8.jar"
NCPU = os.cpu_count()
BB_SCALED = int(os.environ.get("BB_SCALED", "20"))
FRAG_M = int(os.environ.get("FRAG_M", "11"))  # genes per fragmentary taxon (calib1000.py; 5 of 200 at 101 taxa)
CLADE_CAPS = json.loads(os.environ.get("CLADE_CAPS", "{}"))  # e.g. {"B1": 0.9, ...} from calib1000.py
DROPOUT, MIN_CLADE, CLADE_BB_PER_GROUP, MAX_DRAWS = 0.1, 5, 20, 50
METHODS = os.environ.get("METHODS", "astral,astral4,asteroid").split(",")
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"
# Asteroid memory guard (2026-11-28): one run on 10M_4_est_u2 peaked at 71 GB and eight parallel runs exhausted RAM.
# Asteroid keeps one matrix per run of consecutive genes with the same taxon set; peak RSS was about 270 bytes per
# squared gene size summed over those runs. At most ASTEROID_SLOTS runs at once, and each starts only when
# MemAvailable exceeds its estimate plus MEM_MARGIN_GB; a global lock is held for ASTEROID_RAMP s after a start so
# that the next start sees the memory of the previous one.
ASTEROID_SLOTS = int(os.environ.get("ASTEROID_SLOTS", "2"))
MEM_MARGIN_GB = float(os.environ.get("MEM_MARGIN_GB", "40"))
ASTEROID_RAMP = int(os.environ.get("ASTEROID_RAMP", "180"))
BYTES_PER_M2 = 270
LOCKDIR = f"{HERE}/data/full/njm1000"
# Peak memory (2026-11-29): every external run is wrapped in GNU time -v; peaks in GB go to row["mem_gb"].
TIME = ["/usr/bin/time", "-v"] if os.path.exists("/usr/bin/time") and not os.environ.get("NO_MEMTIME") else []
MEM = {}  # per worker: peak GB of the CAST Asteroid runs, keyed by start ("cast_sp", "cast_cal")


def peak_gb(text):
    for line in (text or "").splitlines()[::-1]:
        if "Maximum resident set size" in line:
            return round(int(line.split(":")[1]) / 1e6, 3)
    return None  # shared by every queue (astral2_scale.py changes OUT), 2026-11-29


def load(ils, rep):
    d = glob.glob(f"{SRC}/1000tax-*gen-{ils}/{rep:02d}")[0]
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=f"{d}/true-species.tre", schema="newick", taxon_namespace=tns, rooting="force-rooted")
    lines = [l for l in open(f"{d}/fasttree-exon.tre") if l.strip()][:NG]
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    for t in tns:  # numeric labels -> t#### so that every tool reads them as names
        t.label = f"t{int(t.label):04d}"
    return st, gts, sorted(t.label for t in tns)


_TOK = re.compile(r"[(),;]|[^(),;]+")


def _clusters(line, idx):
    """Leaf index list and the leaf sets (index lists) below every internal node of a Newick string."""
    s = re.sub(r":[^(),;]*", "", line.strip())
    stack, clusters, leaves, after_close = [[]], [], [], False
    for tok in _TOK.findall(s):
        if tok == "(":
            stack.append([])
        elif tok == ")":
            c = stack.pop()
            clusters.append(c)
            stack[-1].extend(c)
            after_close = True
            continue
        elif tok in ",;":
            pass
        elif not tok.strip():
            continue
        elif not after_close:
            i = idx[tok.strip()]
            leaves.append(i)
            stack[-1].append(i)
        after_close = False  # a token right after ")" is an internal node label
    return leaves, clusters


def frag_presence(taxa, gene_taxa, f, rng):
    """njm_fragmentary.frag_presence with FRAG_M genes per fragmentary taxon."""
    fr = set(rng.sample(taxa, round(f * len(taxa))))
    pres = {g: {t for t in sorted(gt) if t not in fr and rng.random() >= DROPOUT} for g, gt in enumerate(gene_taxa)}
    for t in sorted(fr):
        for g in rng.sample(range(len(gene_taxa)), FRAG_M):
            if t in gene_taxa[g]:
                pres[g].add(t)
    return pres


def clade_presence(st, gene_taxa, variant, cap, rng):
    """njm_clade_calib.presence for len(gene_taxa) genes; the backbone takes CLADE_BB_PER_GROUP taxa from each of the 8
    groups of c = 8 (2 at 101 taxa, scaled as for random studies)."""
    taxa = sorted(l.taxon.label for l in st.leaf_node_iter())
    clades = [nd for nd in st.preorder_node_iter() if MIN_CLADE <= len(nd.leaf_nodes()) <= round(cap * len(taxa))]
    backbone = set()
    for S in grid.cut_groups(st, 8):
        backbone |= set(rng.sample(sorted(S), min(CLADE_BB_PER_GROUP, len(S))))
    nb = round(0.2 * len(gene_taxa)) if "B" in variant else 0
    pres = {}
    for g in range(len(gene_taxa)):
        if g < nb:
            study = set(backbone)
        else:
            nd = rng.choice(clades)
            study = {l.taxon.label for l in nd.leaf_nodes()}
            if "O" in variant:
                sis = sorted(l.taxon.label for x in nd.sister_nodes() for l in x.leaf_nodes())
                study |= set(rng.sample(sis, min(2, len(sis))))
        pres[g] = {t for t in sorted(study) if rng.random() >= DROPOUT} & gene_taxa[g]
    return pres


def connected(pres):
    """Taxa in genes with >= 4 taxa, and whether their graph of observed pairs is connected."""
    from scipy.sparse.csgraph import connected_components
    rows = [S for S in pres.values() if len(S) >= 4]
    present = sorted(set().union(*rows))
    idx = {t: i for i, t in enumerate(present)}
    X = np.zeros((len(rows), len(present)), dtype=np.float32)
    for r, S in enumerate(rows):
        X[r, [idx[t] for t in S]] = 1
    return present, connected_components((X.T @ X) > 0, directed=False)[0] == 1


def fast_D(gene_file, taxa):
    """ASTRID's average internode distance (as onekp.matrix and corrected.gene_matrices): for a gene tree on k leaves,
    edges(a, b) = 2 + #nontrivial splits separating a and b, internode count = edges - 1. Splits are deduplicated
    after normalizing, so a degree-2 root is not counted (the 2026-11-08 root fix)."""
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    S = np.zeros((n, n)); N = np.zeros((n, n))
    for line in open(gene_file):
        if not line.strip():
            continue
        leaves, clusters = _clusters(line, idx)
        k = len(leaves)
        pos = {g: j for j, g in enumerate(leaves)}
        first = leaves[0]
        seen, rows = set(), []
        for c in clusters:
            if 2 <= len(c) <= k - 2:
                side = frozenset(c) if first not in c else frozenset(leaves) - frozenset(c)
                if side not in seen:
                    seen.add(side)
                    rows.append([pos[g] for g in side])
        X = np.zeros((len(rows), k), dtype=np.float32)
        for r, cols in enumerate(rows):
            X[r, cols] = 1
        G = X.T @ X
        cnt = X.sum(axis=0)
        E = cnt[:, None] + cnt[None, :] - 2 * G + 2 - 1  # internode count
        ix = np.array(leaves)
        S[np.ix_(ix, ix)] += E
        N[np.ix_(ix, ix)] += 1
    D = np.where(N > 0, S / np.maximum(N, 1), np.nan)
    np.fill_diagonal(D, 0.0)
    return D, N


def asteroid_mem_gb(genes):
    total, last = 0, None
    for line in open(genes):
        if not line.strip():
            continue
        S = frozenset(re.findall(r"[(,]\s*([^(),:;\s]+)", line))
        if S != last:
            total += len(S) ** 2
        last = S
    return BYTES_PER_M2 * total / 1e9


def mem_available_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1e6
    return 0.0


def guarded_asteroid(args, genes):
    """Run Asteroid (args) under the slot and memory guard; returns the CompletedProcess."""
    import fcntl
    need = min(asteroid_mem_gb(genes), 400.0)  # never wait for more than the machine can free
    os.makedirs(LOCKDIR, exist_ok=True)
    while True:  # take a slot
        slot = None
        for i in range(ASTEROID_SLOTS):
            f = open(f"{LOCKDIR}/.asteroid_slot{i}", "w")
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                slot = f
                break
            except OSError:
                f.close()
        if slot:
            break
        time.sleep(60)
    try:
        g = open(f"{LOCKDIR}/.asteroid_mem", "w")
        fcntl.flock(g, fcntl.LOCK_EX)
        while mem_available_gb() < need + MEM_MARGIN_GB:
            time.sleep(60)
        p = subprocess.Popen(TIME + list(args), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        try:
            p.wait(timeout=ASTEROID_RAMP)
        except subprocess.TimeoutExpired:
            pass
        fcntl.flock(g, fcntl.LOCK_UN)
        g.close()
        out, err = p.communicate()
        return subprocess.CompletedProcess(args, p.returncode, out, err)
    finally:
        fcntl.flock(slot, fcntl.LOCK_UN)
        slot.close()


def cast_asteroid(genes, start, prefix):
    """cast.asteroid under the memory guard."""
    r = guarded_asteroid([ASTEROID, "-i", genes, "-p", prefix, "-t", start], genes)
    MEM[prefix.rsplit(".", 1)[-1]] = peak_gb(r.stderr)
    if r.returncode != 0:
        raise subprocess.CalledProcessError(r.returncode, r.args, r.stdout, r.stderr)
    return f"{prefix}.bestTree.newick", float(open(f"{prefix}.scores.txt").read().split()[0])


def run_cast(genes, taxa, prefix, D):
    """cast.main with D given; returns (cast tree, info) with per-stage seconds and Asteroid scores."""
    info = {"secs": {}}
    co.write_csv(f"{prefix}.D.csv", D, taxa)
    t = time.time()
    fills = {"cal": cast.cal_fill(D, taxa, f"{prefix}.cal")}
    info["secs"]["fill_cal"] = round(time.time() - t, 2)
    if np.isnan(D).any():
        t = time.time()
        fills["sp"] = cast.sp_fill(D)
        info["secs"]["fill_sp"] = round(time.time() - t, 2)
    runs = {}
    for s, F in fills.items():
        t = time.time()
        start = tf.fastme(F, taxa, f"{prefix}.{s}")
        info["secs"][f"fastme_{s}"] = round(time.time() - t, 2)
        if start is None:
            info.setdefault("fail", []).append(f"fastme_{s}")
            continue
        t = time.time()
        runs[s] = cast_asteroid(genes, start, f"{prefix}.cast_{s}")
        info["secs"][f"asteroid_{s}"] = round(time.time() - t, 2)
    if not runs:
        return None, info
    pick = max(sorted(runs), key=lambda s: runs[s][1])
    shutil.copy(runs[pick][0], f"{prefix}.cast.tre")
    info |= {"score": {s: r[1] for s, r in runs.items()}, "pick": pick}
    return f"{prefix}.cast.tre", info


def run_astral(genes, prefix):
    with open(f"{prefix}.astral.log", "w") as log:
        r = subprocess.run(TIME + ["java", f"-Xmx{ASTRAL_XMX}", "-jar", ASTRAL_JAR, "-i", genes, "-o", f"{prefix}.astral.tre"],
                           stdout=subprocess.DEVNULL, stderr=log)
    return f"{prefix}.astral.tre", r.returncode


def init_worker():
    os.nice(19 - os.nice(0))
    k = (current_process()._identity or [1])[0] - 1
    os.sched_setaffinity(0, {CORES[k % len(CORES)]})


def wait_for_core():
    while os.getloadavg()[0] > NCPU - MIN_IDLE:
        time.sleep(60)


def run_one(job):
    ils, rep, cond = job
    run = f"{ils}_{rep}_est_{cond}"
    d = f"{OUT}/{run}"
    rowf = f"{d}/row.json"
    row = json.load(open(rowf)) if os.path.exists(rowf) else None
    if row and all(m in row["score"] or m in row["fail"] for m in METHODS) and "cast" in row["score"]:
        return row
    wait_for_core()
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = load(ils, rep)
    if os.path.exists(f"{d}/taxa.txt"):  # clade-based runs drop taxa that appear in no gene
        taxa = open(f"{d}/taxa.txt").read().split()
    sfile = f"{d}/species.tre"
    gf = f"{d}/genes.tre"
    pre = f"{d}/m"
    labels = {}
    if row is None:
        t0 = time.time()
        open(sfile, "w").write(onekp.clean(st) + "\n")
        gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
        sizes = None
        if cond == "full":
            pres = dict(enumerate(gene_taxa))
        elif cond.startswith("c"):
            pres, sizes = onekp.presence(st, gene_taxa, int(cond[1:]), random.Random(f"njm-{ils}-{rep}-est-{cond}"),
                                         labels)
        elif cond.startswith("u"):  # uniform control matched on taxon pairs to c<k> of the same replicate, as njm.py
            k = int(cond[1:])
            sp, _ = onekp.presence(st, gene_taxa, k, random.Random(f"njm-{ils}-{rep}-est-c{k}"))
            pres = onekp.uniform(gene_taxa, onekp.pairs(sp), random.Random(f"njm-{ils}-{rep}-est-u{k}"))
        elif cond.startswith("f"):  # fragmentary taxa, f = cond[1:] / 100
            pres = frag_presence(taxa, gene_taxa, int(cond[1:]) / 100, random.Random(f"njm-frag-{ils}-{rep}-est-{cond}"))
        elif cond[0] in "BO":  # clade-based deletion: variant B, OB or O, level 1-3; redraw until connected
            cap = CLADE_CAPS[cond]
            for k in range(MAX_DRAWS):
                pres = clade_presence(st, gene_taxa, cond.rstrip("123"), cap,
                                      random.Random(f"njm-clade-{ils}-{rep}-est-{cond}-{k}"))
                present, ok = connected(pres)
                if ok:
                    break
            labels_draws = k + 1 if ok else None
            absent = sorted(set(taxa) - set(present))
            st.prune_taxa_with_labels(absent)
            open(sfile, "w").write(onekp.clean(st) + "\n")
            taxa = present
            open(f"{d}/taxa.txt", "w").write("\n".join(taxa) + "\n")
            pres = {g: S & set(taxa) for g, S in pres.items()}
            sizes = {"draws": labels_draws, "absent": len(absent), "cap": cap}
        else:
            scaled = cond.endswith("s")
            k = int(cond[1:].rstrip("s"))
            pres, sizes = nrs.random_presence(st, gene_taxa, k, random.Random(f"njm-rand-{ils}-{rep}-est-r{k}"), labels,
                                              nbb=BB_SCALED if scaled else 2)
        onekp.write_genes(gts, pres, gf)
        if labels:
            open(f"{d}/labels.txt", "w").write(
                "\n".join(labels[g] for g in sorted(pres) if len(pres[g]) >= 4) + "\n")
        prep = round(time.time() - t0, 2)
        t = time.time()
        D, N = fast_D(gf, taxa)
        off = ~np.eye(len(taxa), dtype=bool)
        row = {"run": run, "ils": ils, "rep": rep, "cond": cond, "ntaxa": len(taxa), "ngenes": NG, "groups": sizes,
               "genes_used": sum(len(s) >= 4 for s in pres.values()),
               "missing_frac": round(float(np.isnan(D[off]).mean()), 4),
               "secs": {"prep": prep, "matrix": round(time.time() - t, 2)}, "fail": {}, "score": {}}
        np.save(f"{pre}.D.npy", D)
        json.dump(row, open(rowf, "w"), indent=1)
    D = np.load(f"{pre}.D.npy")
    score = lambda f: metrics.fn_fp(f, sfile, taxa)

    if "cast" not in row["score"]:
        t = time.time()
        tree, info = run_cast(gf, taxa, pre, D)
        row["secs"]["cast"] = round(time.time() - t + row["secs"]["matrix"], 2)  # incl. the matrix, as cast.py
        row["cast"] = info
        row.setdefault("mem_gb", {}).update({k: v for k, v in MEM.items() if v is not None})
        MEM.clear()
        if tree is None:
            row["fail"]["cast"] = "no stage-1 tree"
        for m, f in (("cast", tree), ("cast_sp", f"{pre}.cast_sp.bestTree.newick"),
                     ("cast_cal", f"{pre}.cast_cal.bestTree.newick"), ("astrid_sp", f"{pre}.sp.tre"),
                     ("astrid_cal", f"{pre}.cal.tre")):
            if f and metrics.ok(f):
                row["score"][m] = score(f)
        json.dump(row, open(rowf, "w"), indent=1)

    if cond[0] in "cr" and "refine" not in row["score"] and "refine" not in row["fail"] and "cast" in row["score"]:
        t = time.time()
        try:
            final, info = study_refine.refine(gf, study_refine.read_labels(f"{d}/labels.txt"), f"{pre}.cast.tre", pre)
        except Exception as e:
            final, info = None, {"used": False, "reason": f"error: {e!r}"}
        row["secs"]["refine"] = round(time.time() - t, 2)
        row["refine"] = info
        if info.get("used"):
            row["score"]["refine"] = score(final)
        else:
            row["fail"]["refine"] = info.get("reason")
        json.dump(row, open(rowf, "w"), indent=1)

    only = os.environ.get("ASTRAL_ONLY")
    want_astral = "astral" in METHODS and not os.environ.get("NO_ASTRAL") and (not only or run in only.split(","))
    if want_astral and "astral" not in row["score"] and "astral" not in row["fail"]:
        t = time.time()
        f, rc = run_astral(gf, pre)
        row["secs"]["astral"] = round(time.time() - t, 2)
        row.setdefault("mem_gb", {})["astral"] = peak_gb(open(f"{pre}.astral.log").read())
        if rc == 0 and metrics.ok(f):
            row["score"]["astral"] = score(f)
            row["fail"].pop("astral", None)
        else:
            row["fail"]["astral"] = f"exit {rc}: " + open(f"{pre}.astral.log").read()[-300:]
        json.dump(row, open(rowf, "w"), indent=1)

    if "astral4" in METHODS and "astral4" not in row["score"] and "astral4" not in row["fail"]:
        t = time.time()
        f = f"{pre}.astral4.tre"
        r = subprocess.run(TIME + [ASTRAL4, "-t", "1", "-i", gf, "-o", f], capture_output=True, text=True)
        row["secs"]["astral4"] = round(time.time() - t, 2)
        row.setdefault("mem_gb", {})["astral4"] = peak_gb(r.stderr)
        if r.returncode == 0 and metrics.ok(f):
            row["score"]["astral4"] = score(f)
        else:
            row["fail"]["astral4"] = f"exit {r.returncode}: " + r.stderr[-300:]
        json.dump(row, open(rowf, "w"), indent=1)

    if "asteroid" in METHODS and "asteroid" not in row["score"] and "asteroid" not in row["fail"]:
        t = time.time()
        f = f"{pre}.asteroid.bestTree.newick"
        r = guarded_asteroid([ASTEROID, "-i", gf, "-p", f"{pre}.asteroid", "-r", "10"], gf)
        row["secs"]["asteroid"] = round(time.time() - t, 2)
        row.setdefault("mem_gb", {})["asteroid"] = peak_gb(r.stderr)
        if r.returncode == 0 and metrics.ok(f):
            row["score"]["asteroid"] = score(f)
        else:
            row["fail"]["asteroid"] = f"exit {r.returncode}: " + (r.stderr or r.stdout)[-300:]
        json.dump(row, open(rowf, "w"), indent=1)

    row["done"] = all(m in row["score"] or m in row["fail"] for m in METHODS)
    json.dump(row, open(rowf, "w"), indent=1)
    print(json.dumps({"run": run, "missing": row["missing_frac"], "secs": row["secs"],
                      "nRF": {m: v["nRF"] for m, v in row["score"].items()}}), flush=True)
    return row


def safe_run(job):
    """run_one, but a failure is logged and recorded instead of ending the whole pool.map (2026-11-28)."""
    try:
        return run_one(job)
    except Exception as e:
        import traceback
        print(json.dumps({"run": f"{job[0]}_{job[1]}_est_{job[2]}", "error": repr(e)[-300:]}), flush=True)
        traceback.print_exc()
        return None


def main():
    os.nice(19)
    jobs = [(ils, rep, cond) for rep in REPS for cond in CONDS for ils in ("10M", "500K")]
    with Pool(WORKERS, initializer=init_worker) as pool:
        pool.map(safe_run, jobs, chunksize=1)
    rows = [json.load(open(f)) for f in sorted(glob.glob(f"{OUT}/*/row.json"))]
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(rows, open(RES, "w"), indent=1)


if __name__ == "__main__":
    main()
