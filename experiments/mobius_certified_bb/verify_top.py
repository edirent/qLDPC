import csv, subprocess, re, time
rows=[r for r in csv.DictReader(open('out/best_per_n_k.csv')) if r['weight']=='7' and r['status']=='certified_optimal']
rows=sorted(rows,key=lambda r:-float(r['Q']))[:6]
def parse(p,a,b):
    out=[]
    for t in p.split(' + '):
        if t=='1': out.append((0,0)); continue
        mx=re.search(r'x(\^(\d+))?',t); my=re.search(r'y(\^(\d+))?',t)
        i=(int(mx.group(2)) if mx.group(2) else 1) if mx else 0; j=(int(my.group(2)) if my.group(2) else 1) if my else 0
        out.append((i,j))
    return out
for r in rows:
    a,b,n,k,d=int(r['l']),int(r['m']),int(r['n']),int(r['k']),int(r['d']); A=parse(r['A'],a,b); B=parse(r['B'],a,b); N=a*b
    idx=lambda i,j:(i%a)*b+(j%b)
    HX=[];HZ=[]
    for i in range(a):
        for j in range(b):
            x=z=0
            for (p,q) in A: x^=1<<idx(i+p,j+q); z^=1<<(N+idx(i-p,j-q))
            for (p,q) in B: x^=1<<(N+idx(i+p,j+q)); z^=1<<idx(i-p,j-q)
            HX.append(x);HZ.append(z)
    def rank(rows):
        piv={}
        for v in rows:
            while v:
                h=v.bit_length()-1
                if h in piv: v^=piv[h]
                else: piv[h]=v; break
        return len(piv)
    css=all(bin(x&z).count('1')%2==0 for x in HX for z in HZ)
    kk=n-rank(HX)-rank(HZ)
    line=f"{a} {b} {len(A)} {len(B)} "+" ".join(f"{p} {q}" for p,q in A)+" "+" ".join(f"{p} {q}" for p,q in B)
    w=subprocess.run(['./wit'],input=line+f" 3000 {d}\n",capture_output=True,text=True).stdout.split()
    supp=list(map(int,w[3:])); v=sum(1<<q for q in supp)
    wok= len(supp)==d and all(bin(x&v).count('1')%2==0 for x in HX) and rank(HZ+[v])==rank(HZ)+1
    t0=time.time(); dd=subprocess.run(['./dfs2'],input=line+f" {d-1}\n",capture_output=True,text=True,timeout=3000).stdout.strip()
    print(f"[[{n},{k},{d}]] {r['group']}: CSS={css} k_python={kk} witness_weight={len(supp)} witness_valid={wok}  dfs2(d>{d-1})='{dd}' [{time.time()-t0:.0f}s]",flush=True)
