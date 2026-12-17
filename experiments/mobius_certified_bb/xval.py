import random, subprocess
random.seed(42)
D=subprocess.Popen(['./dfscert'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
I=subprocess.Popen(['./bbeval2'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
stats={'eq':0,'dfs_lower':0,'BUG':0,'n':0}
for (l,m,tA,tB,cnt) in [(6,6,3,3,150),(12,6,3,3,150),(6,8,3,4,100),(12,6,4,4,100),(4,31,3,3,60)]:
    G=[(i,j) for i in range(l) for j in range(m)]; done=0
    while done<cnt:
        A=random.sample(G,tA); B=random.sample(G,tB)
        s=f"{l} {m} {tA} {tB} "+" ".join(f"{a} {b}" for a,b in A)+" "+" ".join(f"{a} {b}" for a,b in B)
        I.stdin.write(s+" 3000 0\n"); k,c,dub=map(int,I.stdout.readline().split())
        if k==0 or c!=1: continue
        D.stdin.write(s+f" {dub}\n"); out=D.stdout.readline()
        if out.startswith("d ="): dd=int(out.split()[2])
        else: dd=None   # proved d > dub -> contradicts ISD witness
        stats['n']+=1; done+=1
        if dd is None or dd>dub: stats['BUG']+=1; print("BUG",l,m,A,B,dub,out)
        elif dd==dub: stats['eq']+=1
        else: stats['dfs_lower']+=1
    print(l,m,tA,tB,stats,flush=True)
