import random, subprocess, time, sys, json
from itertools import combinations
from collections import defaultdict
import numpy as np
from kcompiler import KCompiler
def hull_hp(pts):
    pts=sorted(set(pts))
    if len(pts)<=2:
        if len(pts)<2: return 0.0
        (a,b),(c,d)=pts; return float(np.hypot(a-c,b-d))
    def cr(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[];up=[]
    for p in pts:
        while len(lo)>=2 and cr(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up)>=2 and cr(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    h=lo[:-1]+up[:-1]; per=sum(np.hypot(h[i][0]-h[i-1][0],h[i][1]-h[i-1][1]) for i in range(len(h)))
    return per/2
def mi(v,n):
    v%=n; return v-n if v>n//2 else v
def price(A,B,l,m):
    best=1e9
    for tx in range(l):
        for ty in range(m):
            pts=[(mi(a,l),mi(b,m)) for a,b in A]+[(mi(a+tx,l),mi(b+ty,m)) for a,b in B]+[(0,0)]
            best=min(best,hull_hp(pts))
    return best
def codes_with_k(l,m,K,limit,seed=0):
    KC=KCompiler(l,m); G=[(i,j) for i in range(l) for j in range(m)]
    tri=[((0,0),p,q) for p,q in combinations(G[1:],2)]
    buck=defaultdict(list)
    for S in tri: buck[KC.sig(S)].append(S)
    keys=list(buck); pairs=[(a,b) for a in keys for b in keys if KC.k(a,b)==K]
    w=[len(buck[a])*len(buck[b]) for a,b in pairs]; tot=sum(w)
    rnd=random.Random(seed); out=[]
    for _ in range(limit):
        a,b=rnd.choices(pairs,weights=w)[0]; out.append((rnd.choice(buck[a]),rnd.choice(buck[b])))
    return out,tot
if __name__=="__main__":
    l,m,K,lim,iters=map(int,sys.argv[1:6])
    t0=time.time(); cand,tot=codes_with_k(l,m,K,lim); print(f"{l}x{m} k={K}: {tot} ordered pairs with exactly k={K}; sampled {lim} in {time.time()-t0:.1f}s",flush=True)
    P=subprocess.Popen(['./bbeval'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
    rows=[]
    for A,B in cand:
        s=f"{l} {m} 3 "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)+f" {iters} 0\n"
        P.stdin.write(s); k,c,d=map(int,P.stdout.readline().split())
        assert k==K
        if c==1: rows.append(dict(A=A,B=B,d=d,price=price(A,B,l,m)))
    json.dump(rows,open(f"price_{l}x{m}_k{K}.json","w"))
    d=np.array([r['d'] for r in rows]); p=np.array([r['price'] for r in rows])
    from scipy.stats import spearmanr
    rho=spearmanr(p,d)
    print(f"  connected codes: {len(rows)}; d range {d.min()}..{d.max()}; Spearman(price,d) = {rho.statistic:.3f} (p={rho.pvalue:.1e})")
    for q in [0.5,0.8,0.95]:
        thr=np.quantile(p,q); print(f"  price >= {q:.0%} quantile ({thr:.2f}): mean d={d[p>=thr].mean():.2f} vs all {d.mean():.2f}; share achieving max d: {(d[p>=thr]==d.max()).mean():.3f} vs {(d==d.max()).mean():.3f}")
    print(f"  time {time.time()-t0:.0f}s")
