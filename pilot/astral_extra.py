"""ASTRAL-III with CAST's tree added to its search space (2026-11-09), on every dataset of njm_clade.py.

clade_checks.py found that with outgroup taxa in the clade genes, CAST's tree often has a higher ASTRAL quartet score
than ASTRAL-III's own tree. If ASTRAL-III's set of candidate clusters is what limits it, adding CAST's tree with -e
should raise its score to at least CAST's and lower its error. Reports the quartet score and nRF of the new tree.

  python astral_extra.py [workers]   ->  results/full/astral_extra.json
"""
import json, os, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, pilot
from clade_checks import qscore

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm_clade"


def run_one(d):
    row = json.load(open(f"{d}/row.json"))
    g, s = f"{d}/genes.tre", f"{d}/species.tre"
    taxa = open(f"{d}/m.D.csv").readline().strip().split(",")[1:]
    out = f"{d}/m.astral_e.tre"
    if not metrics.ok(out):
        subprocess.run(f"{pilot.ASTRAL3} -i {g} -e {row['trees']['cast']} -o {out} 2> {d}/m.astral_e.log", shell=True)
    r = {"run": os.path.basename(d), "variant": row["variant"], "level": row["level"], "gt": row["gt"],
         "nrf": {"astral": row["score"]["astral"]["nRF"], "cast": row["score"]["cast"]["nRF"],
                 "astral_e": metrics.score(out, s, taxa)["nRF"]},
         "q_astral_e": qscore(out, g)}
    print(json.dumps(r), flush=True)
    return r


if __name__ == "__main__":
    dirs = sorted(f"{BASE}/{x}" for x in os.listdir(BASE) if os.path.exists(f"{BASE}/{x}/row.json"))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        rows = pool.map(run_one, dirs)
    json.dump(rows, open(f"{HERE}/results/full/astral_extra.json", "w"), indent=1)
