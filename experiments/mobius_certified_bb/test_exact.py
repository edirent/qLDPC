from even import *
random.seed(11)
# Gross & 288 sanity
for (l,m,A,B,kk) in [(12,6,[(3,0),(0,1),(0,2)],[(0,3),(1,0),(2,0)],12),(12,12,[(3,0),(0,2),(0,7)],[(0,3),(1,0),(2,0)],12),(6,6,[(3,0),(0,1),(0,2)],[(0,3),(1,0),(2,0)],12)]:
    L=Lattice(l,m); det=[(o[0],L.colength(L.local(A,o),L.local(B,o))) for o in L.orbs]
    print(f"{l}x{m}: k_local={L.k_local(A,B)} k_global={k_global(l,m,A,B)} known={kk}  nonzero (|O|,c_O)={[d for d in det if d[1]]}")
lats=[(4,6),(6,6),(3,12),(12,6),(4,10),(6,10),(4,14),(6,14),(9,6),(15,6),(8,6),(3,16),(5,8),(7,8),(12,12),(10,12)]
tot=mis=0; t0=time.time()
for (l,m) in lats:
    L=Lattice(l,m); G=[(i,j) for i in range(l) for j in range(m)]; bad=0
    for _ in range(300):
        A=random.sample(G,3); B=random.sample(G,3)
        if L.k_local(A,B)!=k_global(l,m,A,B): bad+=1
    tot+=300; mis+=bad
    print(f"  {l:2d}x{m:2d} (2-part {L.SA}x{L.SB}, r={L.r}): mismatches {bad}/300")
print(f"TOTAL mismatches {mis}/{tot}   ({time.time()-t0:.0f}s)")
