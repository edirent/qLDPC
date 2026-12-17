from even import *
import numpy as np
random.seed(3)
def predict(L,nloc=4000):
    l,m=L.l,L.m; G=[(i,j) for i in range(l) for j in range(m)]; F=L.F; T=comb(len(G),3)
    Ek=0; detail=[]
    for o in L.orbs:
        sz,pa,pb=o
        vals=[F.mul(F.pw(pa,e),F.pw(pb,f)) for (e,f) in G]
        cnt=Counter(vals); n3=0
        for i in range(len(G)):
            for j in range(i+1,len(G)):
                t=vals[i]^vals[j]; n3+=cnt[t]-(t==vals[i])-(t==vals[j])
        q=(n3//3)/T
        if q==0: detail.append((sz,0,0)); continue
        # local Monte Carlo of c given both vanish (sample vanishing trinomials by rejection)
        van=[]
        while len(van)<200:
            S=random.sample(G,3)
            if not (vals[G.index(S[0])]^vals[G.index(S[1])]^vals[G.index(S[2])]): van.append(L.local(S,o))
        cs=[L.colength(random.choice(van),random.choice(van)) for _ in range(nloc)]
        Ec=sum(cs)/len(cs); Ek+=2*sz*q*q*Ec; detail.append((sz,round(q,4),round(Ec,2)))
    return Ek,detail
print(" lattice  r  2-part | predicted E[k] | observed E[k] (1500 global samples) | admissible orbits (|O|, q_O, E[c|adm])")
for (l,m) in [(4,6),(6,6),(3,12),(12,6),(6,10),(4,14),(9,6),(15,6),(8,6),(3,16),(5,8),(12,12)]:
    L=Lattice(l,m); G=[(i,j) for i in range(l) for j in range(m)]
    pe,det=predict(L)
    ks=[k_global(l,m,random.sample(G,3),random.sample(G,3)) for _ in range(1500)]
    ob=sum(ks)/len(ks); se=np.std(ks)/np.sqrt(len(ks))
    print(f"{l:3d}x{m:<3d} {L.r:2d}  {L.SA}x{L.SB}  |   {pe:6.3f}      |   {ob:6.3f} ± {se:.3f}  | {[d for d in det if d[1]]}")
