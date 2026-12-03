"""Low-ILS ASTRAL-II rerun with the original ASTRAL-II (Dryad) full-length FastTree gene trees (2026-11-29).

astral2.py's "low" level (MC6H, model.200.10000000.0.0000001) uses gene trees re-estimated by Liu & Warnow from
half-length alignments (astral2_mc6h/<rep>/g1000.trees). This script uses instead the original Mirarab & Warnow 2015
estimated gene trees of the same condition, downloads/simdata/astral2_dryad_raw/model.200.10000000.0.0000001/<rep>/
estimatedgenetre (species tree s_tree.trees there, byte-identical to astral2_mc6h's). Everything else reproduces
the pipeline behind results/full/astral2_cast.json: njm.run_one's deletion (same seeds, built from the "low" key, so the
taxon deletions are identical to the existing low runs), first 1000 genes, conditions full, c2, c4, c8, u2;
ASTRAL-III (pilot.run_astral -> m.astral.tre), ASTRAL-IV (astral4 -t 1 -> a4.astral4.tre, as astral4_run.py) and
two-start CAST (cast.py -> c.*), scored with metrics.fn_fp as astral2_cast.py. The single-start two-stage method is
not rerun. Rows carry ils "low_dryad"; run dirs data/full/astral2_lowdryad/lowdryad_<rep>_est_<cond>/.

  python /tmp/proj_pilot/astral2_lowdryad.py <reps, e.g. 1-10> [workers] [conds, comma-separated]
      -> results/full/astral2_cast_lowdryad.json (merged by run name)
  python /tmp/proj_pilot/astral2_lowdryad.py --check-genes <out dir> <rep> <cond>
      rebuilds genes.tre from the MC6H source into <out dir> (to compare with data/full/astral2/low_<rep>_est_<cond>)
Launch by the /tmp/proj_pilot symlink: pilot.run_astral shells out with unquoted paths.
"""
import json, os, random, subprocess, sys, time
from multiprocessing import Pool
import dendropy
ARGS = sys.argv[1:]
sys.argv = sys.argv[:1] + ["/nonexistent", "1"]  # njm and onekp parse argv at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import njm, onekp, grid, pilot, metrics
sys.argv = sys.argv[:1] + ARGS

HERE = njm.HERE
SIM = os.path.join(os.path.dirname(os.path.realpath(HERE)), "downloads", "simdata")
COND = "model.200.10000000.0.0000001"
OUT = f"{HERE}/data/full/astral2_lowdryad"
RES = f"{HERE}/results/full/astral2_cast_lowdryad.json"
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
NGENES = 1000


def load(rep, source):
    r = f"{rep:02d}"
    if source == "dryad":
        d = f"{SIM}/astral2_dryad_raw/{COND}/{r}"
        sfile, gfile = f"{d}/s_tree.trees", f"{d}/estimatedgenetre"
    else:
        d = f"{SIM}/astral2_mc6h/{COND}/{r}"
        sfile, gfile = f"{d}/s_tree.trees", f"{d}/g1000.trees"
    tns = dendropy.TaxonNamespace()
    st = dendropy.Tree.get(path=sfile, schema="newick", taxon_namespace=tns, rooting="force-rooted")
    lines = [l for l in open(gfile) if l.strip()][:NGENES]
    assert len(lines) == NGENES, (gfile, len(lines))
    gts = [dendropy.Tree.get(data=l, schema="newick", taxon_namespace=tns, rooting="force-unrooted") for l in lines]
    species = {l.taxon.label for l in st.leaf_node_iter()}
    assert len(tns) == len(species) == 201, (len(tns), len(species))
    assert all(len(t.leaf_nodes()) == 201 for t in gts), "a gene tree lacks taxa"
    for t in tns:
        t.label = f"t{int(t.label):03d}"
    return st, gts, sorted(t.label for t in tns)


def build(rep, cond, d, source):
    """species.tre and genes.tre exactly as njm.run_one (ils key 'low' in the seeds). Returns (taxa, row) or excluded."""
    ils, kind = "low", "est"
    os.makedirs(d, exist_ok=True)
    st, gts, taxa = load(rep, source)
    open(f"{d}/species.tre", "w").write(onekp.clean(st) + "\n")
    gene_taxa = [{l.taxon.label for l in t.leaf_node_iter()} for t in gts]
    c = 2 if cond == "full" else int(cond[1:])
    try:
        sp, sizes = onekp.presence(st, gene_taxa, c, random.Random(f"njm-{ils}-{rep}-{kind}-c{c}"))
    except onekp.TooFewGroups as e:
        if cond != "full":
            return taxa, {"excluded": str(e)}
        sp = None
    if cond == "full":
        pres = dict(enumerate(gene_taxa))
    elif cond.startswith("c"):
        pres = sp
    else:
        pres = onekp.uniform(gene_taxa, onekp.pairs(sp), random.Random(f"njm-{ils}-{rep}-{kind}-u{c}"))
    n = onekp.write_genes(gts, pres, f"{d}/genes.tre")
    return taxa, {"genes_used": n, "pairs": onekp.pairs(pres)}


def run_one(job):
    rep, cond = job
    name = f"lowdryad_{rep}_est_{cond}"
    d = f"{OUT}/{name}"
    out = f"{d}/c.row.json"
    if os.path.exists(out):
        return json.load(open(out))
    taxa, info = build(rep, cond, d, "dryad")
    row = {"run": name, "ils": "low_dryad", "rep": rep, "gt": "est", "cond": cond} | info
    if "excluded" in info:
        json.dump(row, open(out, "w"), indent=1)
        return row
    gf, sfile = f"{d}/genes.tre", f"{d}/species.tre"
    t = time.time()
    pilot.run_astral(gf, f"{d}/m")
    row["secs_astral"] = round(time.time() - t, 1)
    t = time.time()
    subprocess.run([ASTRAL4, "-t", "1", "-i", gf, "-o", f"{d}/a4.astral4.tre"], capture_output=True)
    row["secs_astral4"] = round(time.time() - t, 1)
    t = time.time()
    r = subprocess.run([sys.executable, f"{HERE}/cast.py", gf, f"{d}/c"], capture_output=True, text=True)
    row["secs_cast"] = round(time.time() - t, 2)
    row["fail"] = (r.stderr or r.stdout)[-300:] if r.returncode else None
    row["pick"] = json.load(open(f"{d}/c.cast.json"))["pick"] if os.path.exists(f"{d}/c.cast.json") else None
    trees = {"cast": "c.cast.tre", "cast_sp": "c.cast_sp.bestTree.newick", "cast_cal": "c.cast_cal.bestTree.newick",
             "astrid_sp": "c.sp.tre", "astrid_cal": "c.cal.tre", "astral": "m.astral.tre", "astral4": "a4.astral4.tre"}
    row["score"] = {m: metrics.fn_fp(f"{d}/{f}", sfile, taxa) for m, f in trees.items()}
    json.dump(row, open(out, "w"), indent=1)
    print(json.dumps({k: row[k] for k in ("run", "genes_used", "secs_astral", "secs_astral4", "secs_cast", "pick")} |
                     {m: (v if v == "FAIL" else v["nRF"]) for m, v in row["score"].items()}), flush=True)
    return row


def reps_arg(s):
    if "-" in s:
        a, b = map(int, s.split("-")); return list(range(a, b + 1))
    return [int(x) for x in s.split(",")]


def main():
    if sys.argv[1] == "--check-genes":
        d, rep, cond = sys.argv[2], int(sys.argv[3]), sys.argv[4]
        print(build(rep, cond, d, "mc6h")[1])
        return
    try:
        os.nice(19 - os.nice(0))  # to niceness 19 (macOS refuses increments past the limit)
    except OSError:
        pass
    reps = reps_arg(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    conds = sys.argv[3].split(",") if len(sys.argv) > 3 else list(njm.CONDS)
    jobs = [(rep, cond) for rep in reps for cond in conds]
    t = time.time()
    with Pool(workers) as pool:
        rows = pool.map(run_one, jobs, chunksize=1)
    print(f"{len(jobs)} jobs, wall {round(time.time() - t)} s", flush=True)
    old = json.load(open(RES)) if os.path.exists(RES) else []
    merged = {r["run"]: r for r in old} | {r["run"]: r for r in rows}
    key = lambda r: (r["rep"], r["cond"])
    json.dump(sorted(merged.values(), key=key), open(RES, "w"), indent=1)


if __name__ == "__main__":
    main()
