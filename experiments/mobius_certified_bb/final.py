import json, csv, os
RAW=os.environ.get('RAW','results/raw'); OUT=os.environ.get('OUT','results')
from collections import defaultdict, Counter
def poly(es,a,b):
    t=[]
    for e in es:
        i,j=e//b,e%b; s=("1" if i==0 and j==0 else (("x" if i==1 else f"x^{i}") if i else "")+(("y" if j==1 else f"y^{j}") if j else ""))
        t.append(s)
    return " + ".join(t)
allrows=[]; summ={}
for w,files in [(6,[f'{RAW}/w6.jsonl']),(7,[f'{RAW}/w7{c}.jsonl' for c in 'abcdef'])]:
    R={}
    for f in files:
        for line in open(f): r=json.loads(line); R[(r['a'],r['b'])]=r
    rows=[]
    for (a,b),r in sorted(R.items(),key=lambda x:(x[0][0]*x[0][1],x[0][0])):
        km=r.get('kmin',1)
        for k,v in sorted(r['ks'].items(),key=lambda x:int(x[0])):
            if v['status']=='none': continue
            rows.append(dict(weight=w,group=f"Z{a}xZ{b}",l=a,m=b,n=r['n'],k=int(k),d=v['best'],
                status="certified_optimal" if v['status']=='exact' else "optimum_upper_bound",
                Q=round(int(k)*v['best']**2/r['n'],3),A=poly(v['A'],a,b),B=poly(v['B'],a,b),
                codes_with_k=v['codes'],connected=v['connected'],k_coverage="all k" if km<=1 else f"k>={km}"))
    allrows+=rows
    st=Counter(x['status'] for x in rows)
    cov=Counter(x['k_coverage'] for x in rows)
    groups_cov=Counter(("all k" if R[g].get('kmin',1)<=1 else f"k>={R[g]['kmin']}") for g in R)
    summ[w]=dict(groups=len(R),cells=len(rows),certified=st['certified_optimal'],ub=st['optimum_upper_bound'],groups_by_coverage=dict(groups_cov),
                 total_inequivalent_codes=sum(R[g].get('total',0) for g in R))
with open(f'{OUT}/certified_table_by_group_k.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(allrows[0].keys())); wr.writeheader(); wr.writerows(allrows)
# best per (weight,n,k) across groups
best={}
for r in allrows:
    key=(r['weight'],r['n'],r['k']); c=best.get(key)
    if c is None or r['d']>c['d'] or (r['d']==c['d'] and r['status']=='certified_optimal' and c['status']!='certified_optimal'): best[key]=r
bl=sorted(best.values(),key=lambda r:(r['weight'],r['n'],r['k']))
with open(f'{OUT}/best_per_n_k.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(allrows[0].keys())); wr.writeheader(); wr.writerows(bl)
print(json.dumps(summ,indent=1))
for w in (6,7):
    ex=[r for r in bl if r['weight']==w and r['status']=='certified_optimal']; ub=[r for r in bl if r['weight']==w and r['status']!='certified_optimal']
    print(f"\n== weight {w}: top certified-optimal codes by Q ==")
    for r in sorted(ex,key=lambda r:-r['Q'])[:10]: print(f"  [[{r['n']},{r['k']},{r['d']}]] Q={r['Q']:.2f}  {r['group']}  A={r['A']}  B={r['B']}")
    print(f"   top upper-bound-only cells:")
    for r in sorted(ub,key=lambda r:-r['Q'])[:5]: print(f"  [[{r['n']},{r['k']},<={r['d']}]] Q<={r['Q']:.2f}  {r['group']}")
