# Abelian groups Z_a x Z_b (a|b), automorphisms, and A-orbit representatives under Aut ⋉ translations.
import numpy as np, itertools
def groups(Nmin,Nmax):
    out=[]
    for N in range(Nmin,Nmax+1):
        for a in range(1,int(N**0.5)+1):
            if N%a==0 and (N//a)%a==0: out.append((a,N//a))
    return out
def automorphisms(a,b):
    N=a*b; I=np.arange(N)//b; J=np.arange(N)%b; auts=[]
    qs=[q for q in range(b) if (a*q)%b==0]
    for p in range(a):
        for q in qs:
            for r in range(a):
                for s in range(b):
                    img=((I*p+J*r)%a)*b+((I*q+J*s)%b)
                    if len(np.unique(img))==N: auts.append(img)
    return np.array(auts)
def orbit_reps(a,b,t=3):
    N=a*b; I=np.arange(N)//b; J=np.arange(N)%b
    AUT=automorphisms(a,b)
    sub=lambda x,y: ((I[x]-I[y])%a)*b+((J[x]-J[y])%b)
    oid={}; reps=[]
    for S in itertools.combinations(range(1,N),t-1):
        key=S
        if key in oid: continue
        o=len(reps); full=np.array((0,)+S)
        imgs=AUT[:,full]                      # (|Aut|, t)
        for c in range(t):
            nm=np.sort(sub(imgs,imgs[:,[c]]),axis=1)[:,1:]
            for row in map(tuple,nm): oid.setdefault(row,o)
        reps.append((0,)+S)
    return reps,oid,len(AUT)
if __name__=="__main__":
    G=groups(9,150); print(len(G),"groups; e.g.",G[:8],"...",G[-6:])
    for (a,b) in [(6,12),(12,12),(1,127),(4,31)]:
        reps,oid,na=orbit_reps(a,b); print(f"Z{a}xZ{b}: |Aut|={na}, trinomial orbits={len(reps)} (of {len(oid)} normalized)")
