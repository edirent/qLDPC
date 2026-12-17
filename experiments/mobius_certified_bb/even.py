import random, sys, time
from math import gcd, comb
from collections import Counter, defaultdict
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
# ---------- GF(2^r) with exp/log tables ----------
POLY={1:0b11,2:0b111,3:0b1011,4:0b10011,5:0b100101,6:0b1000011,7:0b10000011,8:0b100011101,9:0b1000010001,10:0b10000001001,12:0b1000001010011}
class GF:
    def __init__(s,r):
        s.r=r; s.q=(1<<r)-1; p=POLY[r]
        s.exp=[0]*(2*s.q+2); s.log=[0]*(1<<r); x=1
        for i in range(s.q):
            s.exp[i]=x; s.log[x]=i; x<<=1
            if x>>r&1: x^=p
        for i in range(s.q,2*s.q+2): s.exp[i]=s.exp[i-s.q]
        assert len(set(s.exp[:s.q]))==s.q, "poly not primitive"
    def mul(s,a,b): return 0 if a==0 or b==0 else s.exp[s.log[a]+s.log[b]]
    def inv(s,a): return s.exp[s.q-s.log[a]]
    def pw(s,a,e): return 0 if a==0 else s.exp[(s.log[a]*e)%s.q]
def rank_gf(F,rows):
    rows=[r[:] for r in rows]; rk=0; ncol=len(rows[0]) if rows else 0
    for c in range(ncol):
        p=next((i for i in range(rk,len(rows)) if rows[i][c]),None)
        if p is None: continue
        rows[rk],rows[p]=rows[p],rows[rk]
        iv=F.inv(rows[rk][c]); rows[rk]=[F.mul(iv,v) for v in rows[rk]]
        for i in range(len(rows)):
            if i!=rk and rows[i][c]:
                f=rows[i][c]; rows[i]=[a^F.mul(f,b) for a,b in zip(rows[i],rows[rk])]
        rk+=1
    return rk
class Lattice:
    def __init__(s,l,m):
        s.l,s.m=l,m; s.l0,s.ea=odd(l); s.m0,s.eb=odd(m); s.SA,s.SB=1<<s.ea,1<<s.eb; s.S=s.SA*s.SB
        s.r=lcm(ordm(s.l0),ordm(s.m0)); s.F=GF(s.r); F=s.F
        al=F.exp[F.q//s.l0]; be=F.exp[F.q//s.m0]
        seen=set(); s.orbs=[]
        for a in range(s.l0):
            for b in range(s.m0):
                if (a,b) in seen: continue
                o={((a<<t)%s.l0,(b<<t)%s.m0) for t in range(s.r)}; seen|=o
                s.orbs.append((len(o),F.pw(al,a),F.pw(be,b)))
    def local(s,S,o):
        _,pa,pb=o; F=s.F; v=[0]*s.S
        for (e,f) in S:
            c=F.mul(F.pw(pa,e),F.pw(pb,f)); e2=e%s.SA; f2=f%s.SB
            for i in range(s.SA):
                if (e2&i)!=i: continue
                for j in range(s.SB):
                    if (f2&j)==j: v[i*s.SB+j]^=c
        return v
    def shift(s,v,di,dj):
        w=[0]*s.S
        for i in range(s.SA-di):
            for j in range(s.SB-dj): w[(i+di)*s.SB+j+dj]=v[i*s.SB+j]
        return w
    def colength(s,vA,vB):
        if vA[0] or vB[0]: return 0
        rows=[s.shift(v,i,j) for v in (vA,vB) for i in range(s.SA) for j in range(s.SB)]
        return s.S-rank_gf(s.F,rows)
    def k_local(s,SA_,SB_):
        return 2*sum(o[0]*s.colength(s.local(SA_,o),s.local(SB_,o)) for o in s.orbs)
def k_global(l,m,SA,SB):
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
