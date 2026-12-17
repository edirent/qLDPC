from even import Lattice, k_global
import numpy as np, random
from math import gcd
random.seed(9)
def rat_orbits(l,m):
    N=l*m//gcd(l,m); seen=set(); out=[]
    for a in range(l):
        for b in range(m):
            if (a,b) in seen: continue
            o=sorted({((t*a)%l,(t*b)%m) for t in range(1,N+1) if gcd(t,N)==1}); seen|=set(o); out.append(o)
    return out
def v2norms(S,signs,l,m,ORB):
    u=np.zeros((l,m))
    for (e,f),s in zip(S,signs): u[e,f]+=s
    U=np.fft.fft2(u); out=[]
    for o in ORB:
        p=1+0j
        for c in o: p*=U[c]
        n=abs(int(round(p.real)))
        if n==0: out.append(99); continue   # exact char-0 zero: infinite valuation
        v=0
        while n%2==0: n//=2; v+=1
        out.append(v)
    return out
SG=[(1,1,1),(1,1,-1),(1,-1,1),(-1,1,1)]
print(" lattice | codes(k>0) | global bound valid | tight(0/1) | tight(best±1) | mean slack(best±1) | per-orbit conj. valid / tight")
for (l,m) in [(6,6),(12,6),(4,6),(3,12),(6,10),(9,6),(4,14),(12,12),(3,7),(3,9),(7,7)]:
    ORB=rat_orbits(l,m); G=[(i,j) for i in range(l) for j in range(m)]
    rows=[]
    while len(rows)<150:
        A=random.sample(G,3); B=random.sample(G,3); k=k_global(l,m,A,B)
        if k==0: continue
        vA01=v2norms(A,(1,1,1),l,m,ORB); vB01=v2norms(B,(1,1,1),l,m,ORB)
        g01=min(sum(min(x,10**3) for x in vA01),sum(min(x,10**3) for x in vB01))
        best=10**9; bestpo=10**9
        for sa in SG:
            va=v2norms(A,sa,l,m,ORB)
            for sb in SG:
                vb=v2norms(B,sb,l,m,ORB)
                best=min(best,min(sum(va),sum(vb)))
                bestpo=min(bestpo,sum(min(x,y) for x,y in zip(va,vb)))
        rows.append((k//2,g01,best,bestpo))
    valid=all(r[0]<=r[1] and r[0]<=r[2] for r in rows)
    t01=sum(r[0]==r[1] for r in rows)/len(rows); tb=sum(r[0]==r[2] for r in rows)/len(rows)
    slack=np.mean([r[2]-r[0] for r in rows])
    pov=all(r[0]<=r[3] for r in rows); pot=sum(r[0]==r[3] for r in rows)/len(rows)
    print(f"{l:3d}x{m:<3d} |   150      |   {valid}             |  {t01:.2f}      |   {tb:.2f}        |   {slack:6.2f}           |  {pov} / {pot:.2f}")
