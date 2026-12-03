"""Step 3: try to improve on ASTRAL-III on the evaluation datasets.

  astral_ext     ASTRAL-III with extra species trees (-f) from calibrated ASTRID-2, calibrated fill +
                 FastME, and TREE-QMC on gene trees, which adds their bipartitions to the search space
  astral_oracle  ASTRAL-III with the true species tree added the same way (diagnostic only: the best a
                 larger search space could do)
  wastral        weighted ASTRAL (ASTER, aLRT mode -L for FastTree's 0-1 support), estimated gene trees only
  astral4        ASTRAL-IV (ASTER, unweighted)
"""
import glob, json, os, re, subprocess, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendropy
import grid, pilot, test_bridge as tb

HERE = os.path.dirname(os.path.abspath(__file__))

def true_tree(ils, rep):
    f = f"{HERE}/data/{ils}_{rep}/true_species.tre"
    if not os.path.exists(f):
        txt = pilot.strip_species(open(grid.species_tree_file(ils, rep)).read())
        open(f, "w").write(re.sub(r":[0-9.eE+-]+", "", txt))
    return f

def run(cmd):
    t = time.time()
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return r.returncode == 0, round(time.time() - t, 1)

def run_one(path):
    r = json.load(open(path))
    ils, rep, kind = r["ils"], r["rep"], r["gt"]
    pre = f"{HERE}/data/{ils}_{rep}/{r['cond']}/{kind}"
    sfile = grid.species_tree_file(ils, rep)
    sc = lambda f: tb.score(sfile, f) if os.path.exists(f) and os.path.getsize(f) > 0 else "FAIL"
    row = {k: r[k] for k in ("ils", "rep", "cond", "gt", "density")}
    row["astral"] = r["score"]["astral"]
    extras = [f for f in (f"{pre}.astrid2cal.tre", f"{pre}.calfill.fillfme.tre", f"{pre}.tqmc_n2.tre") if os.path.exists(f)]
    ext = f"{pre}.extra_species.tre"
    with open(ext, "w") as out:  # ASTRAL -f needs binary trees; TREE-QMC output can have polytomies
        for f in extras:
            t = dendropy.Tree.get(path=f, schema="newick", rooting="force-rooted", preserve_underscores=True)
            t.resolve_polytomies(limit=2)  # also splits the three-way root, which ASTRAL treats as a polytomy
            out.write(t.as_string(schema="newick", suppress_edge_lengths=True, suppress_internal_node_labels=True,
                                  suppress_rooting=True).strip() + "\n")
    ok, row["astral_ext_secs"] = run(f"{pilot.ASTRAL3} -i {pre}.tre -f {ext} -o {pre}.astral_ext.tre 2> {pre}.astral_ext.log")
    row["astral_ext"] = sc(f"{pre}.astral_ext.tre")
    row["n_extra"] = len(extras)
    orc = f"{pre}.extra_oracle.tre"
    open(orc, "w").write(open(true_tree(ils, rep)).read().strip() + "\n")
    run(f"{pilot.ASTRAL3} -i {pre}.tre -f {orc} -o {pre}.astral_oracle.tre 2> {pre}.astral_oracle.log")
    row["astral_oracle"] = sc(f"{pre}.astral_oracle.tre")
    if kind == "est":
        ok, row["wastral_secs"] = run(f"wastral -L -o {pre}.wastral.tre {pre}.tre > /dev/null 2>&1")
        row["wastral"] = sc(f"{pre}.wastral.tre")
    ok, row["astral4_secs"] = run(f"astral4 -o {pre}.astral4.tre {pre}.tre > /dev/null 2>&1")
    row["astral4"] = sc(f"{pre}.astral4.tre")
    return row

def main():
    paths = [p for p in sorted(glob.glob(f"{HERE}/results/grid/*.json")) if json.load(open(p))["rep"] >= 4]
    with Pool(6) as pool:
        rows = pool.map(run_one, paths)
    json.dump(rows, open(f"{HERE}/results/step3.json", "w"), indent=1)

if __name__ == "__main__":
    main()
