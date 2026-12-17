// Exhaustive certified search over 2BGA/BB codes on Z_a x Z_b for one group.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 5
#define MAXN 160
typedef struct{uint64_t w[W];} vec;
static int a,b,N,n,tA=3,tB; static int ADD[MAXN][MAXN],SUB[MAXN][MAXN];
static inline int gb(const vec*x,int i){return (x->w[i>>6]>>(i&63))&1;}
static inline void sx(vec*x,int i){x->w[i>>6]^=1ULL<<(i&63);}
static inline void vxor(vec*x,const vec*y){for(int t=0;t<W;t++)x->w[t]^=y->w[t];}
static inline int vwt(const vec*x){int s=0;for(int t=0;t<W;t++)s+=__builtin_popcountll(x->w[t]);return s;}
static inline int vz(const vec*x){for(int t=0;t<W;t++)if(x->w[t])return 0;return 1;}
static uint64_t rs=0x2545F4914F6CDD1DULL; static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int A[8],B[8];
// ---------- k via Ann(A) ----------
static vec ann[MAXN]; static int D;
static void mulpoly(const int*P,int tp,const vec*x,vec*out){ memset(out,0,sizeof(vec));
  for(int e=0;e<N;e++) if(gb(x,e)) for(int t=0;t<tp;t++) sx(out,ADD[e][P[t]]); }
static void compute_ann(){ // kernel of x -> A*x (N x N)
  static vec cols[MAXN]; // column g = A*e_g ; build augmented elimination on rows of transpose
  // rows r_g = (A*e_g | e_g); eliminate first part; rows that become zero give kernel vectors
  static vec R1[MAXN],R2[MAXN];
  for(int g=0;g<N;g++){ memset(&R1[g],0,sizeof(vec)); memset(&R2[g],0,sizeof(vec)); for(int t=0;t<tA;t++) sx(&R1[g],ADD[g][A[t]]); sx(&R2[g],g);}
  int r=0;
  for(int c=0;c<N;c++){int p=-1;for(int i=r;i<N;i++)if(gb(&R1[i],c)){p=i;break;} if(p<0)continue;
    vec t1=R1[p];R1[p]=R1[r];R1[r]=t1; t1=R2[p];R2[p]=R2[r];R2[r]=t1;
    for(int i=0;i<N;i++) if(i!=r&&gb(&R1[i],c)){vxor(&R1[i],&R1[r]);vxor(&R2[i],&R2[r]);}
    r++;}
  D=0; for(int i=r;i<N;i++) ann[D++]=R2[i]; (void)cols;
}
static int kval(){ if(D==0) return 0; static vec v[MAXN]; for(int i=0;i<D;i++) mulpoly(B,tB,&ann[i],&v[i]);
  int r=0; for(int c=0;c<N&&r<D;c++){int p=-1;for(int i=r;i<D;i++)if(gb(&v[i],c)){p=i;break;} if(p<0)continue;
    vec t=v[p];v[p]=v[r];v[r]=t; for(int i=r+1;i<D;i++) if(gb(&v[i],c)) vxor(&v[i],&v[r]); r++;}
  return 2*(D-r); }
// ---------- code structures ----------
static vec HX[MAXN],E[MAXN]; static int piv[MAXN],rz;
static int chk[MAXN][10],chkn[MAXN],qch[2*MAXN][10],qchn[2*MAXN],cw;
static void build(){
  memset(HX,0,sizeof HX); memset(qchn,0,sizeof qchn); static vec HZ[MAXN]; memset(HZ,0,sizeof HZ); cw=tA>tB?tA:tB;
  for(int r=0;r<N;r++){ chkn[r]=0;
    for(int t=0;t<tA;t++){int q=ADD[r][A[t]]; sx(&HX[r],q); chk[r][chkn[r]++]=q; qch[q][qchn[q]++]=r; sx(&HZ[r],N+SUB[r][A[t]]);}
    for(int t=0;t<tB;t++){int q=N+ADD[r][B[t]]; sx(&HX[r],q); chk[r][chkn[r]++]=q; qch[q][qchn[q]++]=r; sx(&HZ[r],SUB[r][B[t]]);} }
  memcpy(E,HZ,sizeof(vec)*N); rz=0;
  for(int c=0;c<n&&rz<N;c++){int p=-1;for(int i=rz;i<N;i++)if(gb(&E[i],c)){p=i;break;} if(p<0)continue;
    vec t=E[p];E[p]=E[rz];E[rz]=t; for(int i=0;i<N;i++) if(i!=rz&&gb(&E[i],c)) vxor(&E[i],&E[rz]); piv[rz++]=c;}
}
static int nontriv(const vec*v){ vec u=*v; for(int r=0;r<rz;r++) if(gb(&u,piv[r])) vxor(&u,&E[r]); return !vz(&u); }
static int connected(){ static int par[3*MAXN]; int tot=n+N; for(int i=0;i<tot;i++)par[i]=i;
  #define F(x) ({int _x=(x);while(par[_x]!=_x){par[_x]=par[par[_x]];_x=par[_x];}_x;})
  for(int r=0;r<N;r++) for(int t=0;t<chkn[r];t++){int u=F(n+r),v=F(chk[r][t]); par[u]=v;}
  for(int r=0;r<N;r++){ for(int t=0;t<tA;t++){int u=F(N+SUB[r][A[t]]),v=F(N+SUB[r][A[0]]);par[u]=v;}
    for(int t=0;t<tB;t++){int u=F(SUB[r][B[t]]),v=F(N+SUB[r][A[0]]);par[u]=v;} }
  int root=F(0); for(int i=0;i<tot;i++) if(F(i)!=root) return 0; return 1; }
// ISD: returns min weight found; stops as soon as weight <= cut
static int isd(int iters,int cut){ static vec H[MAXN],K[2*MAXN]; int perm[2*MAXN],best=9999;
  for(int it=0;it<iters&&best>cut;it++){
    for(int i=0;i<n;i++)perm[i]=i; for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    memcpy(H,HX,sizeof(vec)*N); int pc[MAXN],rk=0; char isp[2*MAXN]={0};
    for(int kk=0;kk<n&&rk<N;kk++){int c=perm[kk];int p=-1;for(int r=rk;r<N;r++)if(gb(&H[r],c)){p=r;break;} if(p<0)continue;
      vec t=H[p];H[p]=H[rk];H[rk]=t; for(int r=0;r<N;r++) if(r!=rk&&gb(&H[r],c)) vxor(&H[r],&H[rk]); pc[rk++]=c; isp[c]=1;}
    int nf=0,fr[2*MAXN]; for(int kk=0;kk<n;kk++) if(!isp[perm[kk]]) fr[nf++]=perm[kk];
    for(int f=0;f<nf;f++){memset(&K[f],0,sizeof(vec)); sx(&K[f],fr[f]); for(int r=0;r<rk;r++) if(gb(&H[r],fr[f])) sx(&K[f],pc[r]);}
    for(int x=0;x<nf&&best>cut;x++) for(int y=x;y<nf&&best>cut;y++){ vec v=K[x]; if(y!=x) vxor(&v,&K[y]);
      int w=vwt(&v); if(w>=best) continue; if(nontriv(&v)) best=w; }
  }
  return best; }
// ---------- DFS exact distance (v2 logic) with node budget ----------
static int cnt[MAXN],inz[2*MAXN],ban[2*MAXN],Pq[64],plen,dbest,ul[MAXN],up[MAXN],nun,stamp[2*MAXN],sv; static long nodes,budget;
static inline void uadd(int c){up[c]=nun;ul[nun++]=c;}
static inline void udel(int c){int p=up[c],l2=ul[--nun];ul[p]=l2;up[l2]=p;}
static void flipq(int q,int d){inz[q]^=1; for(int t=0;t<qchn[q];t++){int c=qch[q][t]; int was=cnt[c]&1; cnt[c]+=d; if(was)udel(c); else uadd(c);}}
static int lbnd(){ sv++; int lb=0; for(int i=0;i<nun;i++){int c=ul[i],ok=1; for(int t=0;t<chkn[c]&&ok;t++){int q=chk[c][t]; if(!inz[q]&&!ban[q]&&stamp[q]==sv) ok=0;}
  if(ok){lb++; for(int t=0;t<chkn[c];t++){int q=chk[c][t]; if(!inz[q]&&!ban[q]) stamp[q]=sv;}}} int b2=(nun+cw-1)/cw; return lb>b2?lb:b2;}
static void dfs(){ if(++nodes>budget) return;
  if(nun==0){ if(plen>0){ vec u; memset(&u,0,sizeof u); for(int i=0;i<plen;i++) sx(&u,Pq[i]); if(nontriv(&u)&&plen<dbest) dbest=plen;} return; }
  if(plen+lbnd()>=dbest) return;
  int bc=-1,bn=99; for(int i=0;i<nun;i++){int c=ul[i],f=0; for(int t=0;t<chkn[c];t++){int q=chk[c][t]; if(!inz[q]&&!ban[q])f++;} if(f<bn){bn=f;bc=c; if(f<=1)break;}}
  if(bn==0) return;
  for(int t=0;t<chkn[bc];t++){int q=chk[bc][t]; if(inz[q]||ban[q])continue; Pq[plen++]=q; flipq(q,1); dfs(); flipq(q,-1); plen--; if(nodes>budget) return;}
}
static int dfs_exact(int wmax){ // returns exact d (<=wmax) or -1 if budget exceeded
  dbest=wmax+1; nodes=0;
  for(int s=0;s<2;s++){ memset(cnt,0,sizeof cnt); memset(inz,0,sizeof inz); memset(ban,0,sizeof ban); nun=0; plen=0;
    if(s==1) for(int q=0;q<N;q++) ban[q]=1; int st=s?N:0; Pq[plen++]=st; flipq(st,1); dfs(); if(nodes>budget) return -1; }
  return dbest<=wmax? dbest : -2; } // -2: no logical <= wmax (should not happen when wmax>=witness)
// ---------- main ----------
static int dfsfail[2*MAXN+2]; static int bestd[2*MAXN+2],status[2*MAXN+2],repA[2*MAXN+2][8],repB[2*MAXN+2][8]; static long ncode[2*MAXN+2],nconn[2*MAXN+2];
int main(){
  int nreps,screen,longit; long bud;
  int kmin=1; if(scanf("%d %d %d %d %d %d %ld %d",&a,&b,&tB,&nreps,&screen,&longit,&bud,&kmin)<7) return 1; budget=bud;
  N=a*b; n=2*N;
  for(int x=0;x<N;x++)for(int y=0;y<N;y++){int i1=x/b,j1=x%b,i2=y/b,j2=y%b; ADD[x][y]=((i1+i2)%a)*b+(j1+j2)%b; SUB[x][y]=(((i1-i2)%a+a)%a)*b+((j1-j2)%b+b)%b;}
  int (*reps)[4]=malloc(sizeof(int[4])*nreps); for(int i=0;i<nreps;i++) if(scanf("%d %d %d %d",&reps[i][0],&reps[i][1],&reps[i][2],&reps[i][3])!=4) return 1;
  int *oid=NULL; if(tB==3){ int M; if(scanf("%d",&M)!=1)return 1; oid=malloc(sizeof(int)*N*N); for(int i=0;i<N*N;i++)oid[i]=-1;
    for(int i=0;i<M;i++){int u,v,o; if(scanf("%d %d %d",&u,&v,&o)!=3)return 1; oid[u*N+v]=o;} }
  for(int k=0;k<=n;k++){bestd[k]=0;status[k]=0;ncode[k]=0;nconn[k]=0;}
  long total=0; int Bc[8];
  for(int ri=0;ri<nreps;ri++){
    A[0]=reps[ri][1];A[1]=reps[ri][2];A[2]=reps[ri][3]; int myo=reps[ri][0];
    compute_ann(); if(D==0) continue;          // A is a unit -> k=0 for every B
    // enumerate B = {0} ∪ (tB-1)-subset of 1..N-1
    int c[8]; for(int i=0;i<tB-1;i++) c[i]=i+1;
    while(1){
      Bc[0]=0; for(int i=0;i<tB-1;i++) Bc[i+1]=c[i];
      int ok=1;
      // translation-canonical: B (sorted, containing 0) must be lexicographically <= every B - p
      for(int pi=1;pi<tB&&ok;pi++){ int T[8]; for(int t=0;t<tB;t++) T[t]=SUB[Bc[t]][Bc[pi]];
        for(int x=1;x<tB;x++){int v=T[x],y=x-1; while(y>=0&&T[y]>v){T[y+1]=T[y];y--;} T[y+1]=v;}
        for(int t=0;t<tB;t++){ if(T[t]<Bc[t]){ok=0;break;} if(T[t]>Bc[t]) break; } }
      if(ok && tB==3){ int o=oid[Bc[1]*N+Bc[2]]; if(o<myo) ok=0; }
      if(ok){ total++;
        for(int t=0;t<tB;t++) B[t]=Bc[t];
        int k=kval();
        if(k>=kmin){ ncode[k]++; build();
          if(connected()){ nconn[k]++;
            int cut=bestd[k];
            int w=isd(screen,cut);
            if(w>cut){ w=isd(longit,cut);
              if(w>cut) w=isd(longit*15,cut);
              if(w>cut){ int d= dfsfail[k]? -1 : dfs_exact(w); if(d==-1) dfsfail[k]=1;
                if(d==-1){ if(w>bestd[k]){bestd[k]=w;status[k]=2;memcpy(repA[k],A,sizeof A);memcpy(repB[k],B,sizeof B);} }
                else if(d>cut){ bestd[k]=d; status[k]=1; memcpy(repA[k],A,sizeof A); memcpy(repB[k],B,sizeof B); }
              } } } } }
      // next combination
      int i=tB-2; while(i>=0 && c[i]==N-1-(tB-2-i)) i--; if(i<0) break; c[i]++; for(int j=i+1;j<tB-1;j++) c[j]=c[j-1]+1;
    }
  }
  printf("TOTAL %ld\n",total);
  for(int k=1;k<=n;k++) if(ncode[k]){
    printf("K %d codes %ld connected %ld best %d status %s",k,ncode[k],nconn[k],bestd[k],status[k]==1?"exact":status[k]==2?"ub":"none");
    if(status[k]){printf(" A"); for(int t=0;t<tA;t++)printf(" %d",repA[k][t]); printf(" B"); for(int t=0;t<tB;t++)printf(" %d",repB[k][t]);}
    printf("\n"); }
}
