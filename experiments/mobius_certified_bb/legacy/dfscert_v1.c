// Rigorous distance lower bound for translation-invariant 2BGA/BB codes.
// stdin: "l m tA tB A.. B.. wmax"; finds min weight nontrivial Z-logical <= wmax, else proves d > wmax.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 5
typedef struct{uint64_t w[W];} vec;
static int n,l,m,N,cw;  // cw = max column weight (checks per qubit)
static int chk[160][10],chkn[160]; static int qch[320][10],qchn[320];
static vec E[160]; static int piv[160],rz;
static int syn[160],unsat,inz[320],P[64],plen,best; static long nodes;
static int idx(int i,int j){return ((i%l+l)%l)*m+((j%m+m)%m);}
static inline int gb(const vec*a,int i){return (a->w[i>>6]>>(i&63))&1;}
static inline void sbx(vec*a,int i){a->w[i>>6]^=1ULL<<(i&63);}
static int nontrivial(){ vec u; memset(&u,0,sizeof u); for(int i=0;i<plen;i++)sbx(&u,P[i]);
  for(int r=0;r<rz;r++) if(gb(&u,piv[r])) for(int t=0;t<W;t++)u.w[t]^=E[r].w[t];
  for(int t=0;t<W;t++) if(u.w[t]) return 1; return 0;}
static void flip(int q){ inz[q]^=1; for(int t=0;t<qchn[q];t++){int c=qch[q][t]; syn[c]^=1; unsat+= syn[c]?1:-1;} }
static void dfs(){
  nodes++;
  if(unsat==0){ if(plen>0 && nontrivial() && plen<best){best=plen;} return; }
  if(plen + (unsat+cw-1)/cw >= best) return;        // cannot beat current bound
  int c=-1; for(int i=0;i<N;i++) if(syn[i]){c=i;break;}
  for(int t=0;t<chkn[c];t++){int q=chk[c][t]; if(inz[q])continue;
    P[plen++]=q; flip(q); dfs(); flip(q); plen--; }
}
int main(){
  int tA,tB,A[8][2],B[8][2],wmax;
  while(scanf("%d %d %d %d",&l,&m,&tA,&tB)==4){
    for(int i=0;i<tA;i++)if(scanf("%d %d",&A[i][0],&A[i][1])!=2)return 1;
    for(int i=0;i<tB;i++)if(scanf("%d %d",&B[i][0],&B[i][1])!=2)return 1;
    if(scanf("%d",&wmax)!=1)return 1;
    N=l*m;n=2*N; memset(qchn,0,sizeof qchn); cw=tA>tB?tA:tB;
    vec HZ[160]; memset(HZ,0,sizeof HZ);
    for(int i=0;i<l;i++)for(int j=0;j<m;j++){int r=i*m+j; chkn[r]=0;
      for(int q=0;q<tA;q++){int x=idx(i+A[q][0],j+A[q][1]); chk[r][chkn[r]++]=x; qch[x][qchn[x]++]=r; sbx(&HZ[r],N+idx(i-A[q][0],j-A[q][1]));}
      for(int q=0;q<tB;q++){int x=N+idx(i+B[q][0],j+B[q][1]); chk[r][chkn[r]++]=x; qch[x][qchn[x]++]=r; sbx(&HZ[r],idx(i-B[q][0],j-B[q][1]));}}
    memcpy(E,HZ,N*sizeof(vec)); rz=0;
    for(int c=0;c<n&&rz<N;c++){int p=-1;for(int r=rz;r<N;r++)if(gb(&E[r],c)){p=r;break;}if(p<0)continue;
      vec tt=E[p];E[p]=E[rz];E[rz]=tt;for(int r=0;r<N;r++)if(r!=rz&&gb(&E[r],c))for(int t=0;t<W;t++)E[r].w[t]^=E[rz].w[t];piv[rz++]=c;}
    best=wmax+1; nodes=0;
    int starts[2]={0,N};
    for(int s=0;s<2;s++){ memset(syn,0,sizeof syn); memset(inz,0,sizeof inz); unsat=0; plen=0;
      P[plen++]=starts[s]; flip(starts[s]); dfs(); }
    if(best<=wmax) printf("d = %d (exact: found witness and no lighter logical exists)  nodes=%ld\n",best,nodes);
    else printf("d > %d PROVEN  nodes=%ld\n",wmax,nodes);
    fflush(stdout);
  }
}
