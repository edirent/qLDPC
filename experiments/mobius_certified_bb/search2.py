import sys, random, subprocess, json, time
from even import Lattice
lats=[tuple(map(int,x.split('x'))) for x in sys.argv[1].split(',')]
tA,tB=map(int,sys.argv[2].split('+')); budget=int(sys.argv[3]); random.seed(int(sys.argv[4])); out=sys.argv[5]
P=subprocess.Popen(['./bbeval2'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
def evalc(l,m,A,B,iters,abort):
    s=f"{l} {m} {len(A)} {len(B)} "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)+f" {iters} {abort}\n"
    P.stdin.write(s); return tuple(map(int,P.stdout.readline().split()))
best={}
with open(out,'w') as fo:
  for (l,m) in lats:
    G=[(i,j) for i in range(1,l) for j in range(m)]+[(0,j) for j in range(1,m)]
    L=Lattice(l,m); F=L.F
    def mask(S):
        mk=0
        for t,(sz,pa,pb) in enumerate(L.orbs):
            v=0
            for (e,f) in S: v^=F.mul(F.pw(pa,e),F.pw(pb,f))
            if v==0: mk|=1<<t
        return mk
    def draw(t,need=None):
        for _ in range(500):
            S=[(0,0)]+random.sample(G,t-1); mk=mask(S)
            if mk and (need is None or mk&need): return S,mk
        return None,0
    t0=time.time(); n=2*l*m; cnt=0
    while cnt<budget:
        A,mA=draw(tA)
        if A is None: break
        B,_=draw(tB,mA)
        if B is None: continue
        cnt+=1
        k0,c0,_=evalc(l,m,A,B,0,0)
        if k0==0 or c0!=1: continue
        bd=best.get((n,k0),(0,))[0]
        k,c,d=evalc(l,m,A,B,60,bd)
        if d<bd: continue
        k,c,d=evalc(l,m,A,B,1500,bd)
        if d<bd: continue
        if d>bd: best[(n,k)]=(d,A,B); fo.write(json.dumps(dict(n=n,k=k,d_ub=d,l=l,m=m,A=A,B=B,w=tA+tB))+"\n"); fo.flush()
    fr=sorted((kk[1],v[0]) for kk,v in best.items() if kk[0]==n)
    print(f"[{l}x{m} w={tA+tB}] {cnt} cand {time.time()-t0:.0f}s frontier:",fr," best kd^2/n:",max([round(k*d*d/n,2) for k,d in fr] or [0]),flush=True)
