# Exact k-compiler: per orbit, map each polynomial to its principal ideal class in the local ring;
# c_O(A,B) = dim R_O - dim((A_O)+(B_O)) depends only on the two ideal classes -> table lookup.
from even import Lattice, GF, k_global
from itertools import combinations
import random, time
from collections import Counter, defaultdict
def rref(F,rows,ncol):
    rows=[r[:] for r in rows if any(r)]; out=[]; rk=0
    for c in range(ncol):
        p=next((i for i in range(rk,len(rows)) if rows[i][c]),None)
        if p is None: continue
        rows[rk],rows[p]=rows[p],rows[rk]; iv=F.inv(rows[rk][c]); rows[rk]=[F.mul(iv,v) for v in rows[rk]]
        for i in range(len(rows)):
            if i!=rk and rows[i][c]:
                f=rows[i][c]; rows[i]=[a^F.mul(f,b) for a,b in zip(rows[i],rows[rk])]
        rk+=1
    return tuple(tuple(r) for r in rows[:rk])
class KCompiler:
    def __init__(s,l,m):
        s.L=Lattice(l,m); s.ideal_ids=[{} for _ in s.L.orbs]; s.ideals=[[] for _ in s.L.orbs]; s.ctab=[{} for _ in s.L.orbs]
    def sig(s,S):
        L=s.L; out=[]
        for t,o in enumerate(L.orbs):
            v=L.local(S,o)
            if v[0]: out.append(-1); continue          # unit -> whole ring
            basis=rref(L.F,[L.shift(v,i,j) for i in range(L.SA) for j in range(L.SB)],L.S)
            d=s.ideal_ids[t]
            if basis not in d: d[basis]=len(s.ideals[t]); s.ideals[t].append(basis)
            out.append(d[basis])
        return tuple(out)
    def c(s,t,i,j):
        if i<0 or j<0: return 0
        key=(min(i,j),max(i,j)); tab=s.ctab[t]
        if key not in tab:
            L=s.L; rows=[list(r) for r in s.ideals[t][i]+s.ideals[t][j]]
            tab[key]=L.S-len(rref(L.F,rows,L.S))
        return tab[key]
    def k(s,sA,sB):
        return 2*sum(o[0]*s.c(t,sA[t],sB[t]) for t,o in enumerate(s.L.orbs))
if __name__=="__main__":
    random.seed(4)
    for (l,m) in [(12,6),(12,12),(6,20),(4,31)]:
        KC=KCompiler(l,m); G=[(i,j) for i in range(l) for j in range(m)]
        tri=[((0,0),p,q) for p,q in combinations(G[1:],2)]
        t0=time.time(); sigs=[KC.sig(S) for S in tri]; t_sig=time.time()-t0
        # verify on random pairs
        bad=0
        for _ in range(300):
            i,j=random.randrange(len(tri)),random.randrange(len(tri))
            bad+= KC.k(sigs[i],sigs[j])!=k_global(l,m,tri[i],tri[j])
        # exact k-census of ALL ordered pairs via signature buckets
        t0=time.time(); B=Counter(sigs); keys=list(B); census=Counter()
        for a in keys:
            for b in keys: census[KC.k(a,b)]+=B[a]*B[b]
        t_c=time.time()-t0
        npairs=len(tri)**2
        print(f"{l}x{m}: {len(tri)} trinomials -> {len(keys)} signature classes (ideal classes per orbit: {[len(x) for x in KC.ideals]}); "
              f"verify mismatches {bad}/300; census of {npairs:.2e} pairs in {t_sig+t_c:.1f}s")
        print("   exact k-census (k: #ordered pairs):",dict(sorted(census.items())))
