import sys, subprocess, json, time
from groups import groups, orbit_reps
def run(a,b,tB,screen=20,longit=200,budget=200_000_000):
    reps,oid,na=orbit_reps(a,b,3); rid={}
    for (u,v),o in oid.items(): pass
    lines=[f"{a} {b} {tB} {len(reps)} {screen} {longit} {budget} {int(__import__('os').environ.get('KMIN','1'))}"]
    for i,r in enumerate(reps): lines.append(f"{i} {r[0]} {r[1]} {r[2]}")
    if tB==3:
        lines.append(str(len(oid))); lines+= [f"{u} {v} {o}" for (u,v),o in oid.items()]
    t0=time.time()
    out=subprocess.run([__import__('os').environ.get('EXH','./exh')],input="\n".join(lines)+"\n",capture_output=True,text=True).stdout
    res=dict(kmin=int(__import__('os').environ.get('KMIN','1')),a=a,b=b,n=2*a*b,w=3+tB,aut=na,orbits=len(reps),time=round(time.time()-t0,1),ks={})
    for line in out.splitlines():
        p=line.split()
        if p[0]=="TOTAL": res['total']=int(p[1])
        if p[0]=="K":
            k=int(p[1]); d=dict(codes=int(p[3]),connected=int(p[5]),best=int(p[7]),status=p[9])
            if 'A' in p: ia=p.index('A'); ib=p.index('B'); d['A']=list(map(int,p[ia+1:ib])); d['B']=list(map(int,p[ib+1:]))
            res['ks'][k]=d
    return res
if __name__=="__main__":
    a,b,tB=map(int,sys.argv[1:4]); r=run(a,b,tB); print(json.dumps(r))
