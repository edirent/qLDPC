import numpy as np, sys, itertools, random
from bnd import orbits, MV, bnd
random.seed(0)
def best_lift(supp,l,m,ORB,G,exhaust_max=14,iters=3000):
    if not supp: return 0.0
    u=np.zeros(G)
    def val(signs):
        u[:]=0; u[supp]=signs; M,V=MV(u,l,m,ORB); return bnd(M,V,G)
    k=len(supp)
    if k<=exhaust_max:
        best=0
        for bits in range(1<<(k-1)):
            s=np.array([1]+[-1 if (bits>>i)&1 else 1 for i in range(k-1)],float)
            best=max(best,val(s))
        return best
    s=np.ones(k); cur=val(s); best=cur
    for _ in range(iters):
        i=random.randrange(1,k); s[i]*=-1; v=val(s)
        if v>=cur: cur=v; best=max(best,v)
        else: s[i]*=-1
    return best
for which,f in [(144,'L144.txt'),(288,'L288.txt')]:
    l,m=(12,6) if which==144 else (12,12); G=l*m; ORB=orbits(l,m)
    vecs=[]
    for line in open(f):
        t=list(map(int,line.split()))
        if len(t)-1==t[0]: vecs.append(t[1:])
    d=len(vecs[0])
    # 0/1 bound for all, find min
    b01=[]
    for t in vecs:
        u=np.zeros(2*G); u[t]=1; s=0
        for part in (u[:G],u[G:]):
            if part.sum()>0: M,V=MV(part,l,m,ORB); s+=bnd(M,V,G)
        b01.append(s)
    # classes by (wt1,wt2,M,V) signature; best signed lift on one rep per class
    cls={}
    for t,b in zip(vecs,b01):
        u=np.zeros(2*G); u[t]=1
        sig=tuple([int(u[:G].sum()),int(u[G:].sum())]+list(MV(u[:G],l,m,ORB))+list(MV(u[G:],l,m,ORB)))
        cls.setdefault(sig,t)
    lifted=[]
    for sig,t in cls.items():
        s1=[i for i in t if i<G]; s2=[i-G for i in t if i>=G]
        lifted.append(best_lift(s1,l,m,ORB,G)+best_lift(s2,l,m,ORB,G))
    print(f"[[{2*G},12,{d}]]  logicals={len(vecs)} classes={len(cls)}")
    print(f"   0/1 lift : min over logicals = {min(b01):.2f}  max = {max(b01):.2f}")
    print(f"   best ±1  : min over classes  = {min(lifted):.2f}  max = {max(lifted):.2f}   (d = {d})")
