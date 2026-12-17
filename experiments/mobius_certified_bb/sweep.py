import sys, json, time
from groups import groups
from runexh import run
tB=int(sys.argv[1]); Nmin,Nmax=int(sys.argv[2]),int(sys.argv[3]); out=sys.argv[4]; part,nparts=int(sys.argv[5]),int(sys.argv[6])
G=groups(Nmin,Nmax)
G=[g for i,g in enumerate(sorted(G,key=lambda g:g[0]*g[1])) if i%nparts==part]
done=set()
try:
    for line in open(out): r=json.loads(line); done.add((r['a'],r['b']))
except FileNotFoundError: pass
with open(out,'a') as f:
    for (a,b) in G:
        if (a,b) in done: continue
        r=run(a,b,tB); f.write(json.dumps(r)+"\n"); f.flush()
        print(f"Z{a}xZ{b} n={2*a*b} w={3+tB}: {r['time']}s", {k:(v['best'],v['status'][0]) for k,v in r['ks'].items() if v['status']!='none'},flush=True)
