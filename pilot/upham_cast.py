"""Two-start CAST on the Upham et al. mammal orders (2026-11-08). No reference tree exists, so the questions are
which start CAST's selection picks on real data, and how the trees compare by family monophyly and with ASTRAL-III.

For each order in data/full/upham_<ORDER> (built by upham.py): rebuild ASTRID's matrix with the fixed
onekp.matrix (degree-2 root collapsed), then calibrated fill + FastME, shortest-path fill + FastME, Asteroid -t
from each, and CAST = the Asteroid result with the better score. ASTRAL-III and Asteroid (random starts) trees
from upham.py are reused; they read the gene trees directly and are unaffected by the matrix fix.

  python upham_cast.py <dir containing Data_S2_geneTree_files/> ORDER [ORDER ...]  ->  results/full/upham_cast.json
"""
import json, os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import upham, onekp, metrics, mas, corrected as co

HERE = os.path.dirname(os.path.abspath(__file__))
ASTEROID = f"{HERE}/bin/asteroid_v1.0_start"


def run(order):
    d = f"{HERE}/data/full/upham_{order}"
    alns, family = upham.read_alignments(order)
    taxa = sorted(set().union(*alns.values()))
    ids = [f"t{i:04d}" for i in range(len(taxa))]
    fams = {}
    for i, t in enumerate(taxa):
        fams.setdefault(family[t], set()).add(i)
    fams = {f: frozenset(S) for f, S in fams.items() if len(S) >= 2}
    gf = f"{d}/genes.tre"
    D, N = onekp.matrix(gf, ids)
    co.write_csv(f"{d}/v2.D.csv", D, ids)
    off = ~np.eye(len(ids), dtype=bool)
    row = {"order": order, "taxa": len(ids), "missing_frac": round(float(np.isnan(D[off]).mean()), 3),
           "trees": {"astral": f"{d}/m.astral.tre", "asteroid": f"{d}/m.asteroid.bestTree.newick"},
           "secs": {}, "asteroid_score": {}}
    t = time.time()
    row["trees"]["calfill"] = co.astrid_py(D, ids, f"{d}/v2.calpy")
    row["secs"]["calfill"] = round(time.time() - t, 2)
    t = time.time()
    row["trees"]["spfill"], row["spfill_info"] = mas.spfill(D, ids, f"{d}/v2.spfill")
    row["secs"]["spfill"] = round(time.time() - t, 2)
    for m, start in (("cast_cal", "calfill"), ("cast_sp", "spfill")):
        t = time.time()
        subprocess.run([ASTEROID, "-i", gf, "-p", f"{d}/v2.{m}", "-t", row["trees"][start]], capture_output=True)
        row["trees"][m], row["secs"][m] = f"{d}/v2.{m}.bestTree.newick", round(time.time() - t, 2)
        row["asteroid_score"][m] = float(open(f"{d}/v2.{m}.scores.txt").read().split()[0])
    row["asteroid_score"]["asteroid"] = float(open(f"{d}/m.asteroid.scores.txt").read().split()[0])
    sc = {m: row["asteroid_score"][m] for m in ("cast_cal", "cast_sp")}
    row["cast_pick"] = max(sc, key=sc.get)  # higher is better
    row["trees"]["cast"] = row["trees"][row["cast_pick"]]
    row["monophyly"] = {m: upham.monophyly(f, ids, fams) for m, f in row["trees"].items()}
    row["nrf_to_astral"] = {m: onekp.nrf(f, row["trees"]["astral"], ids) for m, f in row["trees"].items() if m != "astral"}
    row["nrf_cal_sp"] = onekp.nrf(row["trees"]["cast_cal"], row["trees"]["cast_sp"], ids)
    print(json.dumps({k: row[k] for k in ("order", "missing_frac", "cast_pick", "asteroid_score", "nrf_cal_sp")} |
                     {"mono": {m: v if v == "FAIL" else v["monophyletic"] for m, v in row["monophyly"].items()},
                      "nrf_to_astral": row["nrf_to_astral"]}), flush=True)
    return row


if __name__ == "__main__":
    rows = [run(o) for o in sys.argv[2:]]
    json.dump(rows, open(f"{HERE}/results/full/upham_cast.json", "w"), indent=1)
