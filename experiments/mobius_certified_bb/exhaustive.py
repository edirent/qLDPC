import sys, subprocess, json, time
from itertools import combinations
from collections import defaultdict
from kcompiler import KCompiler
l,m=int(sys.argv[1]),int(sys.argv[2]); ks=[int(x) for x in sys.argv[3].split(',')] if sys.argv[3]!='all' else None
screen=int(sys.argv[4]); out=sys.argv[5]
def canon1(S,l,m): return min(tuple(sorted(((a-p)%l,(b-q)%m) for a,b in S)) for p,q in S)
t0=time.time()
KC=KCompiler(l,m); G=[(i,j) for i in range(l) for j in range(m)]
tri=[((0,0),p,q) for p,q in combinations(G[1:],2)]
buck=defaultdict(list)
for S in tri: buck[KC.sig(S)].append(S)
keys=list(buck); byk=defaultdict(list)
for a in keys:
    for b in keys: byk[KC.k(a,b)].append((a,b))
targets=sorted(k for k in byk if k>0) if ks is None else ks
P=subprocess.Popen(['./bbeval'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
def ev(A,B,iters,abort):
    s=f"{l} {m} 3 "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)+f" {iters} {abort}\n"
    P.stdin.write(s); return tuple(map(int,P.stdout.readline().split()))
res={}
for K in targets:
    codes=set()
    for a,b in byk[K]:
        for A in buck[a]:
            cA=canon1(A,l,m)
            for B in buck[b]:
                cB=canon1(B,l,m); codes.add(min((cA,cB),(cB,cA)))
    codes=sorted(codes); best=0; surv=[]; nconn=0; t1=time.time()
    for A,B in codes:
        k,c,d=ev(A,B,0,0)
        if c!=1: continue
        nconn+=1
        k,c,d=ev(A,B,screen,best)
        if d<best: continue          # explicit witness: d <= found weight < best
        if d>best: best=d; surv=[]
        surv.append((A,B))
    # long ISD on survivors to remove false ties
    surv2=[]
    for A,B in surv:
        k,c,d=ev(A,B,screen*20,best)
        if d==best: surv2.append((A,B))
    res[K]=dict(distinct=len(codes),connected=nconn,best_d_ub=best,survivors=len(surv2),reps=surv2[:5])
    print(f"{l}x{m} k={K}: {len(byk[K])} sig-pairs -> {len(codes)} inequivalent codes ({nconn} connected); max d_ub={best}; survivors={len(surv2)}  [{time.time()-t1:.0f}s]",flush=True)
json.dump({str(k):v for k,v in res.items()},open(out,'w'))
print(f"total {time.time()-t0:.0f}s")
