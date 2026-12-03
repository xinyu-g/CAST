import itertools, random, statistics
import dendropy
from dendropy.simulate import treesim
random.seed(3)
n=100
def cut(tree,c):
    clades=[tree.seed_node]
    while len(clades)<c:
        big=max((x for x in clades if not x.is_leaf()), key=lambda x: len(x.leaf_nodes()))
        clades.remove(big); clades.extend(big.child_nodes())
    return clades
def density(tree,c,b):
    clades=cut(tree,c)
    sets=[[l.taxon.label for l in x.leaf_nodes()] for x in clades]
    pdm=tree.phylogenetic_distance_matrix()
    lab={t.label:t for t in tree.taxon_namespace}
    obs=set()
    def add(T):
        for a,b_ in itertools.combinations(sorted(set(T)),2): obs.add((a,b_))
    for i,S in enumerate(sets):
        others=[(statistics.mean(pdm(lab[S[0]],lab[t]) for t in O[:3]),j) for j,O in enumerate(sets) if j!=i]
        j=min(others)[1]
        add(S+random.sample(sets[j],min(2,len(sets[j]))))
    bb=[]
    for S in sets:
        k=len(S) if len(S)<=2 else max(2,round(b*len(S))) if b else 2
        bb+=random.sample(S,min(k,len(S)))
    add(bb)
    sizes=sorted(len(S) for S in sets)
    return len(obs)/(n*(n-1)/2), sizes
res={}
for rep in range(20):
    t=treesim.birth_death_tree(birth_rate=1.0, death_rate=0.0, num_extant_tips=n)
    for i,l in enumerate(t.leaf_node_iter()): l.taxon.label=f"t{i}"
    for c in (2,4,8):
        for b in (0,0.3,0.6):
            d,s=density(t,c,b)
            res.setdefault((c,b),[]).append((d,min(s)))
print("c   b     density mean [min,max]   smallest clade (median)")
for (c,b),v in sorted(res.items()):
    ds=[x[0] for x in v]; ms=sorted(x[1] for x in v)
    print(f"{c}  {('min' if b==0 else b):>4}   {statistics.mean(ds):.2f} [{min(ds):.2f},{max(ds):.2f}]   {ms[len(ms)//2]}  (min {ms[0]})")
