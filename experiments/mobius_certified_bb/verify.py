import json, subprocess, sys
rows={}
for f in ['resW7.jsonl','resW8.jsonl']:
    for line in open(f):
        r=json.loads(line); rows[(r['n'],r['k'],r['l'],r['m'],r['w'])]=r   # last = best per key
cand=sorted(rows.values(),key=lambda r:-r['k']*r['d_ub']**2/r['n'])
# keep best few per (n,w) family
seen={}; pick=[]
for r in cand:
    key=(r['n'],r['w'])
    if seen.get(key,0)<3: pick.append(r); seen[key]=seen.get(key,0)+1
pick=pick[:int(sys.argv[1])]
P=subprocess.Popen(['./bbeval2'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
out=open('verified.jsonl','a')
for r in pick:
    A,B=r['A'],r['B']
    s=f"{r['l']} {r['m']} {len(A)} {len(B)} "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)+f" {int(sys.argv[2])} 0\n"
    P.stdin.write(s); k,c,d=map(int,P.stdout.readline().split())
    r2=dict(r); r2['d_ub_long']=d; r2['iters']=int(sys.argv[2]); out.write(json.dumps(r2)+"\n"); out.flush()
    print(f"w={r['w']} {r['l']}x{r['m']}  [[{r['n']},{k},{r['d_ub']}]] -> long ISD d_ub={d}   kd^2/n: {k*r['d_ub']**2/r['n']:.2f} -> {k*d*d/r['n']:.2f}",flush=True)
