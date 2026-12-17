import sys, json, time
from ortools.sat.python import cp_model
def build(l,m,A,B):
    N=l*m; idx=lambda i,j:(i%l)*m+(j%m)
    HX=[];HZ=[]
    for i in range(l):
        for j in range(m):
            r=set();z=set()
            for (a,b) in A: r^={idx(i+a,j+b)}; z^={N+idx(i-a,j-b)}
            for (a,b) in B: r^={N+idx(i+a,j+b)}; z^={idx(i-a,j-b)}
            HX.append(sum(1<<q for q in r)); HZ.append(sum(1<<q for q in z))
    return N,HX,HZ
def ech(rows):
    piv={}
    for v in rows:
        while v:
            h=v.bit_length()-1
            if h in piv: v^=piv[h]
            else: piv[h]=v; break
    return piv
def reduce(v,piv):
    while v:
        h=v.bit_length()-1
        if h in piv: v^=piv[h]
        else: return v
    return 0
def kernel(rows,n):
    # basis of {x: r.x=0 for all r}
    piv={}; R=[]
    M=[r for r in rows]
    # gaussian elimination to RREF over columns
    pcols=[]; mat=[]
    for r in M:
        for (c,pr) in zip(pcols,mat):
            if r>>c&1: r^=pr
        if r:
            c=r.bit_length()-1
            for i in range(len(mat)):
                if mat[i]>>c&1: mat[i]^=r
            pcols.append(c); mat.append(r)
    free=[c for c in range(n) if c not in set(pcols)]
    basis=[]
    for f in free:
        v=1<<f
        for (c,pr) in zip(pcols,mat):
            if pr>>f&1: v|=1<<c
        basis.append(v)
    return basis
def xlogicals(n,HX,HZ):
    ker=kernel(HZ,n); piv=ech(HX); out=[]
    for v in ker:
        r=reduce(v,piv)
        if r: out.append(v); piv=ech(list(piv.values())+[v])
    return out
def certify(l,m,A,B,tlimit=600,ub=None):
    N,HX,HZ=build(l,m,A,B); n=2*N; XL=xlogicals(n,HX,HZ)
    md=cp_model.CpModel(); z=[md.NewBoolVar(f"z{i}") for i in range(n)]; T=md.NewConstant(1)
    for r in HX:
        lits=[z[q] for q in range(n) if r>>q&1]; md.AddBoolXOr(lits+[T])   # even parity
    ys=[]
    for xj in XL:
        y=md.NewBoolVar(""); lits=[z[q] for q in range(n) if xj>>q&1]
        md.AddBoolXOr(lits+[y.Not()])   # y == parity(lits)
        ys.append(y)
    md.AddBoolOr(ys); md.AddBoolOr([z[0],z[N]])
    if ub: md.Add(sum(z)<=ub)
    md.Minimize(sum(z))
    s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=tlimit; s.parameters.num_workers=2
    t0=time.time(); st=s.Solve(md)
    return dict(k=len(XL),status=s.StatusName(st),best=s.ObjectiveValue() if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None,lb=s.BestObjectiveBound(),time=round(time.time()-t0,1))
if __name__=="__main__":
    l,m=int(sys.argv[1]),int(sys.argv[2]); A=json.loads(sys.argv[3]); B=json.loads(sys.argv[4]); tl=float(sys.argv[5])
    print(certify(l,m,A,B,tl))
