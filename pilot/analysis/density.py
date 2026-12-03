import itertools
n=100
def dens(c,r,o):
    s=n//c; clades=[list(range(i*s,(i+1)*s)) for i in range(c)]
    obs=set()
    def add(T):
        for a,b in itertools.combinations(sorted(T),2): obs.add((a,b))
    for i,C in enumerate(clades):
        add(C+clades[(i+1)%c][:o])          # clade study + o outgroups from a neighbor clade
    add([t for C in clades for t in C[:r]])   # backbone
    return len(obs)/4950
for c in (2,4,5,10):
    print(c, ["r=%d o=%d: %.2f"%(r,o,dens(c,r,o)) for r in (2,5) for o in (0,2)])
