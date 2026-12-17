import sys, random, subprocess, json, time
from itertools import combinations
from even import Lattice
lats=[tuple(map(int,x.split('x'))) for x in sys.argv[1].split(',')]
budget=int(sys.argv[2]); seed=int(sys.argv[3]); out=sys.argv[4]
random.seed(seed)
P=subprocess.Popen(['./bbeval'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
def evalc(l,m,A,B,iters,abort):
    s=f"{l} {m} 3 "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)+f" {iters} {abort}\n"
    P.stdin.write(s); k,c,d=map(int,P.stdout.readline().split()); return k,c,d
best={}; rec=[]
with open(out,'w') as fo:
  for (l,m) in lats:
    G=[(i,j) for i in range(l) for j in range(m)]
    try:
        L=Lattice(l,m); F=L.F
    except Exception as ex:
        L=None; print(f"[{l}x{m}] no admissibility field ({ex}); unfiltered",flush=True)
    def mask(S):
        if L is None: return 1
        mk=0
        for t,(sz,pa,pb) in enumerate(L.orbs):
            v=0
            for (e,f) in S: v^=F.mul(F.pw(pa,e),F.pw(pb,f))
            if v==0: mk|=1<<t
        return mk
    gen=[]  # general trinomials containing 1
    for p,q in combinations(G[1:],2): gen.append(((0,0),p,q))
    brav=[((a,0),(0,b),(0,c)) for a in range(1,l) for b in range(m) for c in range(b+1,m)]
    pools={}
    for name,lst in (("gen",gen),("brav",brav)):
        ms=[(S,mask(S)) for S in lst]; pools[name]=[x for x in ms if x[1]]
    t0=time.time(); n=2*l*m; cnt=0
    while cnt<budget:
        kind=random.choice([x for x in ("gen","brav") if pools[x]] or ["none"])
        if kind=="none": break
        A,mA=random.choice(pools[kind])
        if kind=="brav":
            # B of transposed Bravyi form y^a + x^b + x^c
            cand=[((0,a),(b,0),(c,0)) for (_,(a,b),(c,d)) in []]
            B=None
            for _ in range(200):
                a=random.randrange(1,m); b,c=sorted(random.sample(range(l),2)); S=((0,a),(b,0),(c,0))
                if mask(S)&mA: B=S; break
            if B is None: continue
        else:
            for _ in range(200):
                B,mB=random.choice(pools["gen"])
                if mB&mA: break
            else: continue
        cnt+=1
        k0,c0,_=evalc(l,m,A,B,0,0)
        if k0==0 or c0!=1: continue
        key=(n,k0); bd=best.get(key,(0,))[0]
        k,c,d=evalc(l,m,A,B,60,bd)       # screening: abort as soon as weight < current best
        if d<bd: continue
        k,c,d=evalc(l,m,A,B,1500,bd)     # confirm
        if d<bd: continue
        if d>bd or random.random()<0.3:
            if d>bd: best[key]=(d,l,m,A,B,kind)
            fo.write(json.dumps(dict(n=n,k=k,d_ub=d,l=l,m=m,A=A,B=B,kind=kind))+"\n"); fo.flush()
    print(f"[{l}x{m}] done {cnt} cand in {time.time()-t0:.0f}s; frontier:",
          sorted((kk[1],v[0]) for kk,v in best.items() if kk[0]==n),flush=True)
