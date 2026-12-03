"""Gene-number comparison (2026-11-24): mean nRF of njm_v2 (200 genes, old CAST script) vs njm_genes.py at 200/500/1000
genes (cast.py), paired CAST - ASTRAL-III with 95% bootstrap CI and W/T/L, and paired new - old at 200 genes.
  python njm_genes_summary.py > results/full/njm_genes_summary.txt"""
import json,statistics as S,random
M=["astral","astral4","asteroid","cast","cast_sp","cast_cal","calfill","spfill","astrid2p","njs"]
def get(r,m):
    sc=r["score"]; v=sc.get(m)
    if v in (None,"FAIL") and m in("spfill","cast_sp"): v=sc.get({"spfill":"calfill","cast_sp":"cast_cal"}[m])
    return None if v in (None,"FAIL") else v["nRF"]
def mean(rs,m):
    v=[get(r,m) for r in rs]; v=[x for x in v if x is not None]
    return f"{S.mean(v):.3f}" if v else "–"
old=json.load(open("results/full/njm_v2.json"))
for r in old: r["ils"],r["rep"],r["gt"],r["cond"]=r["run"].split("_")
D={"200old":old}|{ng:[r for r in json.load(open(f"results/full/njm_g{ng}.json")) if "score" in r] for ng in (200,500,1000)}
print("rows",{k:len(v) for k,v in D.items()}, "excluded200",sum("excluded" in r for r in json.load(open("results/full/njm_g200.json"))))
for k in ("est","true"):
  print(f"\n{k}: method | cond | 200 old script | 200 new | 500 | 1000")
  for m in ["astral","cast","calfill","astrid2p"]:
    for c in ("full","u2","c2","c4","c8"):
      print(f"{m:8} {c:4}", " ".join(f"{mean([r for r in D[g] if r['gt']==k and r['cond']==c],m):>6}" for g in ("200old",200,500,1000)))
# paired CAST - ASTRAL per NG with bootstrap CI and W/T/L
def key(r): return (r["ils"],str(r["rep"]),r["gt"],r["cond"])
print("\nCAST - ASTRAL-III paired, structured conds (c2,c4,c8)")
for g in (200,500,1000):
  for k in ("est","true"):
    for c in ("c2","c4","c8"):
      ds=[get(r,"cast")-get(r,"astral") for r in D[g] if r["gt"]==k and r["cond"]==c]
      rng=random.Random(1); bs=sorted(S.mean(rng.choices(ds,k=len(ds))) for _ in range(2000))
      w=sum(x<-1e-9 for x in ds); l=sum(x>1e-9 for x in ds)
      print(g,k,c,f"{S.mean(ds):+.3f} [{bs[50]:+.3f},{bs[1949]:+.3f}] W/T/L {w}/{len(ds)-w-l}/{l}")
# old vs new 200 for CAST, calfill paired
print("\n200 genes new - old script (paired), CAST and calfill")
O={key(r):r for r in old}
for m in ("cast","calfill"):
  for k in ("est","true"):
    for c in ("c2","c4","c8"):
      ds=[get(r,m)-get(O[key(r)],m) for r in D[200] if r["gt"]==k and r["cond"]==c and key(r) in O]
      print(m,k,c,f"{S.mean(ds):+.3f} n={len(ds)}")
