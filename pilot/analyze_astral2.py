"""ASTRAL-II 201-taxon benchmark summary: the analyze_full.py tables on results/full/astral2.json.

Each ILS level is its own "dataset" (astral2-high, astral2-low). analyze_full.main() is run with its loader and output
directory swapped, and its summary_<metric>.{md,json} are renamed to results/full/astral2_<metric>.{md,json}.

  python analyze_astral2.py [nRF|nQD]
"""
import json, os, shutil, sys
import analyze_full as af

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results/full"
TMP = f"{RES}/.astral2_tmp"

def load():
    rows = json.load(open(f"{RES}/astral2.json"))
    for r in rows:
        r["dataset"] = f"astral2-{r['ils']}"
    return rows

def main():
    os.makedirs(TMP, exist_ok=True)
    af.load, af.RES = load, TMP  # TMP holds no upham_*.json, so that section is skipped
    af.main()
    for ext in ("md", "json"):
        shutil.move(f"{TMP}/summary_{af.METRIC}.{ext}", f"{RES}/astral2_{af.METRIC}.{ext}")
    os.rmdir(TMP)

if __name__ == "__main__":
    main()
