import json
from certify import certify
jobs=[]
for f,(l,m) in [("ex_6x6.json",(6,6)),("ex_6x8.json",(6,8)),("ex_4x12.json",(4,12))]:
    R=json.load(open(f))
    for k,v in sorted(R.items(),key=lambda x:int(x[0])):
        if v['best_d_ub']>0: jobs.append((l,m,int(k),v['best_d_ub'],v['reps'][0]))
for (l,m,k,d,(A,B)) in jobs:
    r=certify(l,m,A,B,tlimit=240)
    ok = r['status']=='OPTIMAL' and int(r['best'])==d
    print(f"Z{l}xZ{m} k={k}: exhaustive max d_ub={d}; CP-SAT on winner: {r['status']} d={r['best']} lb={r['lb']} ({r['time']}s)  => {'CERTIFIED OPTIMAL [['+str(2*l*m)+','+str(k)+','+str(d)+']]' if ok else 'not certified'}",flush=True)
