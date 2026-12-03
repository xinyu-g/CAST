import numpy as np
rng=np.random.default_rng(1)
n=100
def missing(P):  # P: taxa x genes boolean presence
    C=(P.astype(int)@P.T.astype(int))>0
    return (np.triu(~C,1)).sum()
def rep(f,R=200):
    return np.mean([missing(f()) for _ in range(R)]), np.mean([missing(f())>0 for _ in range(R)])
for k in (50,200):
  for miss in (0.2,0.4,0.6):
    print("uniform k=%d miss=%.1f"%(k,miss), rep(lambda: rng.random((n,k))>miss))
# fragmentary: 20 taxa present in m random genes, others present w.p. 0.95
for k in (50,200):
  for m in (3,5,10):
    def f():
      P=rng.random((n,k))>0.05
      for t in range(20):
        P[t]=False; P[t,rng.choice(k,m,replace=False)]=True
      return P
    print("fragmentary k=%d m=%d"%(k,m), rep(f))
# divergence-dependent: presence prob decays with taxon depth rank (proxy), 0.95 -> 0.2
for k in (50,200):
    pr=np.linspace(0.95,0.2,n)
    print("divergence k=%d"%k, rep(lambda: rng.random((n,k))<pr[:,None]))
