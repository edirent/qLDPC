import random, math
from math import gcd
def odd(n):
    e=0
    while n%2==0: n//=2; e+=1
    return n,e
def ordm(n):
    if n==1: return 1
    k,v=1,2%n
    while v!=1: v=v*2%n; k+=1
    return k
def lcm(a,b): return a*b//gcd(a,b)
def r_of(l,m): return lcm(ordm(odd(l)[0]),ordm(odd(m)[0]))
def k_of(l,m,SA,SB):
    N=l*m
    rows=[]
    for i in range(l):
        for j in range(m):
            v=0
            for (a,b) in SA: v|=1<<(((i+a)%l)*m+(j+b)%m)
            for (a,b) in SB: v|=1<<(N+((i+a)%l)*m+(j+b)%m)
            rows.append(v)
    piv={}
    rk=0
    for v in rows:
        while v:
            h=v.bit_length()-1
            if h in piv: v^=piv[h]
            else: piv[h]=v; rk+=1; break
    return 2*N-2*rk
random.seed(1)
print("known codes:")
for (l,m,name) in [(6,6,"[[72,12,6]]"),(15,3,"[[90,8,10]]"),(9,6,"[[108,8,10]]"),(12,6,"[[144,12,12]]"),(12,12,"[[288,12,18]]"),(30,6,"[[360,12,<=24]]"),(21,18,"[[756,16,<=34]]")]:
    print(f"  {name:16s} l={l:2d} m={m:2d} odd=({odd(l)[0]},{odd(m)[0]}) 2-pow=({odd(l)[1]},{odd(m)[1]}) r={r_of(l,m)}")
res=[]
S=300
for l in range(3,16):
    for m in range(l,16):
        if not (18<=l*m<=90): continue
        G=[(a,b) for a in range(l) for b in range(m)]
        ks=[]
        for _ in range(S):
            SA=random.sample(G,3); SB=random.sample(G,3)
            ks.append(k_of(l,m,SA,SB))
        pk=sum(k>0 for k in ks)/S
        res.append((r_of(l,m),l,m,pk,max(ks),sum(ks)/S, odd(l)[1]+odd(m)[1]))
res.sort()
print("\n r  l  m  P(k>0) maxk  meank  e_x+e_y")
for t in res: print(f"{t[0]:2d} {t[1]:2d} {t[2]:2d}  {t[3]:.3f}  {t[4]:3d}  {t[5]:5.2f}  {t[6]}")
import collections
agg=collections.defaultdict(list)
for t in res: agg[t[0]].append(t[3])
print("\nmean P(k>0) by r:",{r:round(sum(v)/len(v),3) for r,v in sorted(agg.items())})
