"""ASTRAL-IV with more search rounds on the NJMerge study-combination datasets at c=8 (2026-12-01).

Tests whether the ASTRAL-IV search failure at c=8 (lower quartet score than ASTRAL-III on 38 of 39 datasets with
default settings) disappears with more rounds: `astral4 -t 1 -R` (= -r 16 -s 16; default -r 4 -s 4), against the
default ASTRAL-IV tree (v2.astral4.tre) and ASTRAL-III (m.astral.tre) of the same run. Every tree is scored under the
quartet objective with ASTRAL-III -q on the same gene trees, and against the true species tree with metrics.fn_fp.

  python astral4_rounds.py [WORKERS]  ->  results/full/astral4_rounds.json
"""
import json, os, re, subprocess, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics, pilot, tree_free as tf

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = f"{HERE}/data/full/njm"
ASTRAL4 = os.path.join(os.path.dirname(sys.executable), "astral4")
OUT = f"{HERE}/results/full/astral4_rounds.json"


def qscore(tree, genes, log):
    subprocess.run(f'{pilot.ASTRAL3} -q "{tree}" -i "{genes}" -o "{log}.scored.tre" 2> "{log}"', shell=True)
    m = re.search(r"Final quartet score is: (\d+)", open(log).read())
    return int(m.group(1)) if m else None


def one(name):
    d = f"{BASE}/{name}"
    genes, true, taxa = f"{d}/genes.tre", f"{d}/species.tre", tf.read_taxa(d)
    out = f"{d}/r16.astral4.tre"
    secs = None
    if not metrics.ok(out):
        t = time.time()
        subprocess.run([ASTRAL4, "-t", "1", "-R", "-i", genes, "-o", out], capture_output=True)
        secs = round(time.time() - t, 1)
    row = {"run": name, "secs_r16": secs}
    for key, f in (("astral3", "m.astral.tre"), ("astral4", "v2.astral4.tre"), ("astral4_r16", "r16.astral4.tre")):
        p = f"{d}/{f}"
        if not metrics.ok(p):
            row[key] = "FAIL"
            continue
        row[key] = {"nRF": metrics.fn_fp(p, true, taxa)["nRF"], "q": qscore(p, genes, f"{d}/q4r.{key}.log")}
    print(json.dumps(row), flush=True)
    return row


if __name__ == "__main__":
    names = sorted(x for x in os.listdir(BASE) if re.match(r"^(10M|500K)_\d+_(est|true)_c8$", x))
    print(len(names), "datasets", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        rows = p.map(one, names)
    json.dump(rows, open(OUT, "w"), indent=1)
    ok = [r for r in rows if all(isinstance(r[k], dict) and r[k]["q"] for k in ("astral3", "astral4", "astral4_r16"))]
    lower = lambda a: sum(r[a]["q"] < r["astral3"]["q"] for r in ok)
    print(f"{len(ok)} scored; quartet score below ASTRAL-III: default {lower('astral4')}, -R {lower('astral4_r16')}")
    for k in ("astral3", "astral4", "astral4_r16"):
        print(k, "mean nRF", round(sum(r[k]["nRF"] for r in ok) / len(ok), 4))
