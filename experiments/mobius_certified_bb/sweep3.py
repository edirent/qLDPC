import sys, json, os
from groups import groups
from runexh import run
part,nparts=int(sys.argv[1]),int(sys.argv[2]); out=sys.argv[3]
done=set()
for f in ['w7a.jsonl','w7b.jsonl','w7c.jsonl','w7d.jsonl','w7e.jsonl','w7f.jsonl']:
    try:
        for line in open(f): r=json.loads(line); done.add((r['a'],r['b']))
    except FileNotFoundError: pass
G=[g for g in sorted(groups(9,150),key=lambda g:g[0]*g[1]) if g not in done]
G=[g for i,g in enumerate(G) if i%nparts==part]
with open(out,'a') as f:
    for (a,b) in G:
        os.environ['KMIN']='10' if a*b>=105 else ('6' if a*b>=96 else '1')
        r=run(a,b,4); f.write(json.dumps(r)+"\n"); f.flush()
        print(f"Z{a}xZ{b} n={2*a*b} kmin={r['kmin']}: {r['time']}s",{k:(v['best'],v['status'][0]) for k,v in r['ks'].items() if v['status']!='none'},flush=True)
