"""Run the original wQMC (max-cut-tree, Linux x86-64) in Docker on the c=4 quartet sets."""
import csv, json, os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot, test_bridge as tb

P = pilot.P
WQMC_DIR = f"{P}/dl/wqmc_pack"

def read_matrix(path):
    rows = list(csv.reader(open(path)))
    return rows[0][1:], np.array([[np.nan if x == "NA" else float(x) for x in r[1:]] for r in rows[1:]])

def write_wqmc(path, Q, topo, w):
    """wQMC format: a,b|c,d:W with integer taxa, separated by spaces."""
    pairs = np.array([[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]])
    keep = w > 0
    Qo = np.take_along_axis(Q[keep], pairs[topo[keep]], axis=1)
    ws = w[keep] / w[keep].max() * 1000
    with open(path, "w") as f:
        f.write(" ".join(f"{a},{b}|{c},{d}:{x:.6f}" for (a, b, c, d), x in zip(Qo, ws)))

def main(datasets):
    for rep, kind in datasets:
        pre = f"{P}/data/{rep}/c4_b0/{kind}"
        if not os.path.exists(f"{pre}.D.csv"):
            print(json.dumps({"rep": rep, "gt": kind, "skipped": "no matrix yet"}), flush=True); continue
        taxa, D = read_matrix(f"{pre}.D.csv")
        _, N = read_matrix(f"{pre}.N.csv")
        Q, topo, gap, Nm = tb.full_quartets(D, N)
        m = tb.bridge_multiplier(Q, tb.gene_presence(f"{P}/data/{rep}/c4_b0/{kind}.tre", taxa))
        row = {"rep": rep, "gt": kind}
        for wname, w in (("base", gap * Nm), ("bridge", gap * m)):
            q = f"{WQMC_DIR}/{rep}_{kind}_{wname}.q"
            write_wqmc(q, Q, topo, w)
            t = time.time()
            r = subprocess.run(
                f"docker run --rm --platform linux/amd64 -v {WQMC_DIR}:/w -w /w ubuntu:22.04 "
                f"./max-cut-tree qrtt={os.path.basename(q)} weights=on otre={os.path.basename(q)}.tre",
                shell=True, capture_output=True, text=True)
            secs = time.time() - t
            out = f"{q}.tre"
            if r.returncode != 0 or not os.path.exists(out):
                row[f"{wname}+wqmc"] = {"error": r.stderr[-300:]}; continue
            # map integer labels back to taxon names for scoring
            import re
            txt = re.sub(r"(?<=[(,])(\d+)(?=[),])", lambda mm: taxa[int(mm.group(1))], open(out).read())
            named = f"{pre}.{wname}.wqmc.tre"; open(named, "w").write(txt)
            row[f"{wname}+wqmc"] = {**tb.score(f"{P}/sp/{rep}/s_tree.trees", named), "sec_emulated": round(secs, 1)}
            os.remove(q)
        print(json.dumps(row), flush=True)

if __name__ == "__main__":
    main([(1, "true"), (1, "est"), (2, "true"), (2, "est")])
