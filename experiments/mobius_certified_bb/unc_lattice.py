import numpy as np, random, math
from math import gcd
def bound(u,l,m):
    U=np.fft.fft2(u.reshape(l,m))   # complex characters of Z_l x Z_m
    N=l*m//gcd(l,m)
    seen=set(); V=0; M=0
    for a in range(l):
        for b in range(m):
            if (a,b) in seen: continue
            orb={((t*a)%l,(t*b)%m) for t in range(1,N+1) if gcd(t,N)==1}
            seen|=orb
            prod=1.0+0j
            for (c,d) in orb: prod*=U[c,d]
            nrm=round(prod.real)
            if abs(prod)<0.5:   # exact zero on whole Galois orbit
                continue
            M+=len(orb); v=0; n=abs(nrm)
            while n%2==0: n//=2; v+=1
            V+=v
    G=l*m
    return (M/G)*2**(2*V/M), M, V
l,m=12,6
G=l*m
def vec(S):
    u=np.zeros(G); 
    for (a,b) in S: u[(a%l)*m+b%m]=1
    return u
print("subgroup indicators (bound should equal weight):")
for (h1,h2) in [(1,1),(2,1),(1,2),(2,2),(4,1),(3,3),(4,2),(12,6)]:
    S=[(i*(l//h1),j*(m//h2)) for i in range(h1) for j in range(h2)]
    b,M,V=bound(vec(S),l,m); print(f"  |H|={h1*h2:3d}  bound={b:6.2f}  M={M} V={V}")
random.seed(0); viol=0; ratios=[]
for t in range(3000):
    w=random.randint(1,40); S=random.sample([(a,b) for a in range(l) for b in range(m)],w)
    b,_,_=bound(vec(S),l,m); viol+= b>w+1e-6; ratios.append(b/w)
print("random vectors: violations =",viol," max bound/weight =",round(max(ratios),3)," mean =",round(sum(ratios)/len(ratios),3))
# Gross polynomials themselves
for name,S in [("A=x^3+y+y^2",[(3,0),(0,1),(0,2)]),("B=y^3+x+x^2",[(0,3),(1,0),(2,0)])]:
    b,M,V=bound(vec(S),l,m); print(f"{name}: weight 3, bound={b:.2f}, M={M}, V={V}")
