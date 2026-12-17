import json, sys, numpy as np
from collections import defaultdict
from kcompiler import KCompiler
for f,(l,m) in [("price_12x6_k12.json",(12,6)),("price_12x6_k16.json",(12,6))]:
    rows=json.load(open(f)); KC=KCompiler(l,m)
    grp=defaultdict(list)
    for r in rows:
        A=[tuple(x) for x in r['A']]; B=[tuple(x) for x in r['B']]
        sa,sb=KC.sig(A),KC.sig(B); grp[(sa,sb)].append(r['d'])
    d=np.array([r['d'] for r in rows]); tot_var=d.var()
    within=sum(len(v)*np.var(v) for v in grp.values())/len(d)
    print(f"{f}: {len(rows)} codes, {len(grp)} signature-pair classes; total var(d)={tot_var:.2f}, within-class var={within:.2f}  -> signature explains {1-within/tot_var:.0%} of variance")
    big=sorted(grp.items(),key=lambda kv:-len(kv[1]))[:8]
    for k_,v in big: print(f"    class size {len(v):4d}: d values {dict(sorted(__import__('collections').Counter(v).items()))}")
