import json, glob, sys
from collections import defaultdict
def load(files):
    R=[]
    for f in files:
        for line in open(f): R.append(json.loads(line))
    return R
def summarize(R,w):
    rows=[]
    for r in R:
        for k,v in r['ks'].items():
            if v['status']=='none': continue
            rows.append(dict(a=r['a'],b=r['b'],n=r['n'],k=int(k),d=v['best'],st=v['status'],A=v.get('A'),B=v.get('B'),codes=v['codes'],conn=v['connected']))
    groups=len(R); cells=len(rows); exact=sum(r['st']=='exact' for r in rows)
    # best per (n,k) across groups
    best=defaultdict(lambda:None)
    for r in rows:
        key=(r['n'],r['k']); cur=best[key]
        if cur is None or r['d']>cur['d'] or (r['d']==cur['d'] and r['st']=='exact' and cur['st']!='exact'): best[key]=r
    return rows,groups,cells,exact,best
if __name__=="__main__":
    for w,files in [(6,['w6.jsonl']),(7,['w7a.jsonl','w7b.jsonl'])]:
        R=load(files); rows,groups,cells,exact,best=summarize(R,w)
        print(f"== weight {w}: {groups} groups done, {cells} (group,k) cells with a connected code; certified exact: {exact} ({exact/cells:.0%}); upper-bound only: {cells-exact}")
        top=sorted(best.values(),key=lambda r:-r['k']*r['d']**2/r['n'])[:12]
        for r in top: print(f"   [[{r['n']},{r['k']},{r['d']}]] Q={r['k']*r['d']**2/r['n']:.2f} on Z{r['a']}xZ{r['b']} ({r['st']})")
