// Rigorous min-distance certifier v2 for 2BGA/BB codes on Z_l x Z_m.
// usage: ./dfs2 wid nw < "l m tA tB A.. B.. wmax"   (worker wid of nw; split at depth SPLIT)
// Improvements: (1) start 2 (right qubit 0) only searches u=0 logicals; (2) branch on unsatisfied
// check with fewest free candidates; (3) disjoint-unsat lower bound; (4) static work split for parallelism.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 5
typedef struct{uint64_t w[W];} vec;
static int n,l,m,N,cw,wid=0,nw=1,SPLIT=3;
static int chk[160][10],chkn[160],qch[320][10],qchn[320];
static vec E[160]; static int piv[160],rz;
static int cnt[160],unsat,inz[320],ban[320],P[64],plen,best; static long nodes,leafid;
static int unsatlist[160],upos[160],nun;
static int idx(int i,int j){return ((i%l+l)%l)*m+((j%m+m)%m);}
static inline int gb(const vec*a,int i){return (a->w[i>>6]>>(i&63))&1;}
static inline void sbx(vec*a,int i){a->w[i>>6]^=1ULL<<(i&63);}
static int nontrivial(){ vec u; memset(&u,0,sizeof u); for(int i=0;i<plen;i++)sbx(&u,P[i]);
  for(int r=0;r<rz;r++) if(gb(&u,piv[r])) for(int t=0;t<W;t++)u.w[t]^=E[r].w[t];
  for(int t=0;t<W;t++) if(u.w[t]) return 1; return 0;}
static inline void uadd(int c){upos[c]=nun;unsatlist[nun++]=c;}
static inline void udel(int c){int p=upos[c];int last=unsatlist[--nun];unsatlist[p]=last;upos[last]=p;}
static void flip(int q,int d){ inz[q]^=1; for(int t=0;t<qchn[q];t++){int c=qch[q][t]; int was=cnt[c]&1; cnt[c]+=d; if(was)udel(c); else uadd(c);} }
static int stamp[320],stampv=1;
static int lowerbound(){ // greedy set of unsat checks with pairwise disjoint free-candidate sets
  stampv++; int lb=0;
  for(int i=0;i<nun;i++){int c=unsatlist[i],ok=1;
    for(int t=0;t<chkn[c]&&ok;t++){int q=chk[c][t]; if(!inz[q]&&!ban[q]&&stamp[q]==stampv) ok=0;}
    if(ok){lb++; for(int t=0;t<chkn[c];t++){int q=chk[c][t]; if(!inz[q]&&!ban[q]) stamp[q]=stampv;}}}
  int b2=(nun+cw-1)/cw; return lb>b2?lb:b2;
}
static void dfs(int depth){
  nodes++;
  if(nun==0){ if(plen>0 && nontrivial() && plen<best) best=plen; return; }
  if(plen + lowerbound() >= best) return;
  int bc=-1,bn=99;
  for(int i=0;i<nun;i++){int c=unsatlist[i],f=0; for(int t=0;t<chkn[c];t++){int q=chk[c][t]; if(!inz[q]&&!ban[q])f++;}
    if(f<bn){bn=f;bc=c; if(f<=1)break;}}
  if(bn==0) return;
  for(int t=0;t<chkn[bc];t++){int q=chk[bc][t]; if(inz[q]||ban[q])continue;
    if(depth==SPLIT){ long id=leafid++; if(id%nw!=wid) continue; }
    P[plen++]=q; flip(q,+1); dfs(depth+1); flip(q,-1); plen--; }
}
int main(int argc,char**argv){
  if(argc>=3){wid=atoi(argv[1]);nw=atoi(argv[2]);}
  int tA,tB,A[8][2],B[8][2],wmax;
  while(scanf("%d %d %d %d",&l,&m,&tA,&tB)==4){
    for(int i=0;i<tA;i++)if(scanf("%d %d",&A[i][0],&A[i][1])!=2)return 1;
    for(int i=0;i<tB;i++)if(scanf("%d %d",&B[i][0],&B[i][1])!=2)return 1;
    if(scanf("%d",&wmax)!=1)return 1;
    N=l*m;n=2*N; memset(qchn,0,sizeof qchn); cw=tA>tB?tA:tB;
    static vec HZ[160]; memset(HZ,0,sizeof HZ);
    for(int i=0;i<l;i++)for(int j=0;j<m;j++){int r=i*m+j; chkn[r]=0;
      for(int q=0;q<tA;q++){int x=idx(i+A[q][0],j+A[q][1]); chk[r][chkn[r]++]=x; qch[x][qchn[x]++]=r; sbx(&HZ[r],N+idx(i-A[q][0],j-A[q][1]));}
      for(int q=0;q<tB;q++){int x=N+idx(i+B[q][0],j+B[q][1]); chk[r][chkn[r]++]=x; qch[x][qchn[x]++]=r; sbx(&HZ[r],idx(i-B[q][0],j-B[q][1]));}}
    memcpy(E,HZ,N*sizeof(vec)); rz=0;
    for(int c=0;c<n&&rz<N;c++){int p=-1;for(int r=rz;r<N;r++)if(gb(&E[r],c)){p=r;break;}if(p<0)continue;
      vec tt=E[p];E[p]=E[rz];E[rz]=tt;for(int r=0;r<N;r++)if(r!=rz&&gb(&E[r],c))for(int t=0;t<W;t++)E[r].w[t]^=E[rz].w[t];piv[rz++]=c;}
    best=wmax+1; nodes=0; leafid=0;
    for(int s=0;s<2;s++){
      memset(cnt,0,sizeof cnt); memset(inz,0,sizeof inz); memset(ban,0,sizeof ban); nun=0; plen=0;
      if(s==1) for(int q=0;q<N;q++) ban[q]=1;      // right-anchored search: only logicals with empty left part
      int st= s==0?0:N; P[plen++]=st; flip(st,+1); dfs(0);
    }
    if(best<=wmax) printf("FOUND %d nodes=%ld\n",best,nodes); else printf("PROVEN_GT %d nodes=%ld\n",wmax,nodes);
    fflush(stdout);
  }
}
