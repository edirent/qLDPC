import random
from math import gcd, comb
from collections import Counter
import sys; sys.path.insert(0,'/home/claude'); 
def ordm(n):
    k,v=1,2%n
    while v!=1: v=v*2%n; k+=1
    return k
def lcm(a,b): return a*b//gcd(a,b)
IRR={1:0b11,2:0b111,3:0b1011,4:0b10011,5:0b100101,6:0b1000011,8:0b100011011,10:0b10000001001,12:0b1000001010011}
def gf(r):
    poly=IRR[r]
    def mul(a,b):
        p=0
        while b:
            if b&1:p^=a
            b>>=1;a<<=1
            if a>>r&1:a^=poly
        return p
    return mul
def prim(r,mul):
    q=(1<<r)-1
    fac=[p for p in range(2,q+1) if q%p==0 and all(p%d for d in range(2,p))]
    for g in range(2,1<<r):
        ok=True
        for p in fac:
            x,e=1,q//p; b=g
            while e:
                if e&1:x=mul(x,b)
                b=mul(b,b);e>>=1
            if x==1: ok=False;break
        if ok: return g
def pw(g,e,mul):
    x=1
    while e:
        if e&1:x=mul(x,g)
        g=mul(g,g);e>>=1
    return x
def predict(l,m):
    r=lcm(ordm(l),ordm(m)); mul=gf(r); g=prim(r,mul); q=(1<<r)-1
    al=pw(g,q//l,mul); be=pw(g,q//m,mul)
    G=[(i,j) for i in range(l) for j in range(m)]; T=comb(len(G),3)
    seen=set(); Ek=0
    for a in range(l):
        for b in range(m):
            if (a,b) in seen: continue
            o={((a*2**t)%l,(b*2**t)%m) for t in range(r)}; seen|=o
            pa,pb=pw(al,a,mul),pw(be,b,mul)
            vals=[mul(pw(pa,i,mul),pw(pb,j,mul)) for (i,j) in G]
            cnt=Counter(vals); n3=0
            # count unordered triples i<j<k with v_i^v_j^v_k==0
            for i in range(len(G)):
                for j in range(i+1,len(G)):
                    t=vals[i]^vals[j]
                    n3+=cnt[t]-(t==vals[i])-(t==vals[j])
            n3//=3
            qo=n3/T; Ek+=2*len(o)*qo*qo
    return Ek
def k_of(l,m,SA,SB):
    N=l*m; piv={}; rk=0
    for i in range(l):
        for j in range(m):
            v=0
            for (a,b) in SA: v|=1<<(((i+a)%l)*m+(j+b)%m)
            for (a,b) in SB: v|=1<<(N+((i+a)%l)*m+(j+b)%m)
            while v:
                h=v.bit_length()-1
                if h in piv: v^=piv[h]
                else: piv[h]=v; rk+=1; break
    return 2*N-2*rk
random.seed(5)
print(" l  m   r  predicted E[k]  observed E[k] (2000 samples)")
for (l,m) in [(3,7),(3,9),(3,11),(3,13),(3,15),(5,5),(5,7),(5,9),(5,11),(7,7),(7,9),(9,9)]:
    r=lcm(ordm(l),ordm(m)); pe=predict(l,m)
    G=[(i,j) for i in range(l) for j in range(m)]
    ks=[k_of(l,m,random.sample(G,3),random.sample(G,3)) for _ in range(2000)]
    print(f"{l:2d} {m:2d} {r:3d}   {pe:8.3f}        {sum(ks)/len(ks):8.3f}")
