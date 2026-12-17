import numpy as np, sys
from math import gcd
def orbits(l,m):
    N=l*m//gcd(l,m); seen=set(); out=[]
    for a in range(l):
        for b in range(m):
            if (a,b) in seen: continue
            o=sorted({((t*a)%l,(t*b)%m) for t in range(1,N+1) if gcd(t,N)==1}); seen|=set(o); out.append(o)
    return out
def MV(u,l,m,ORB):
    U=np.fft.fft2(u.reshape(l,m)); M=V=0
    for o in ORB:
        p=1+0j
        for c in o: p*=U[c]
        if abs(p)<0.5: continue
        nr=abs(int(round(p.real))); M+=len(o); v=0
        while nr%2==0: nr//=2; v+=1
        V+=v
    return M,V
def bnd(M,V,G): return 0.0 if M==0 else (M/G)*2**(2*V/M)
def main():
    which=int(sys.argv[1]); l,m=(12,6) if which==144 else (12,12); G=l*m; ORB=orbits(l,m)
    rows=[]
    for line in open(sys.argv[2]):
        t=list(map(int,line.split()))
        if len(t)-1!=t[0]: continue
        u=np.zeros(2*G); u[t[1:]]=1
        u1,u2=u[:G],u[G:]
        M1,V1=MV(u1,l,m,ORB); M2,V2=MV(u2,l,m,ORB)
        b=bnd(M1,V1,G)*(u1.sum()>0)+bnd(M2,V2,G)*(u2.sum()>0)
        rows.append((t[0],int(u1.sum()),int(u2.sum()),M1,V1,M2,V2,b))
    d=rows[0][0]
    bs=np.array([r[7] for r in rows])
    print(f"code n={2*G}, d={d}, #min-weight logicals={len(rows)}")
    print(f"  arithmetic bound: max={bs.max():.2f} mean={bs.mean():.2f} median={np.median(bs):.2f}  (ratio max/d={bs.max()/d:.3f})")
    from collections import Counter
    print("  (wt1,wt2,M1,V1,M2,V2) most common:",Counter(r[1:7] for r in rows).most_common(6))
    
if __name__=="__main__": main()
