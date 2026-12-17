// batch evaluator: stdin lines "l m t a1 b1 .. at bt  c1 d1 .. ct dt iters abort"
// prints: k connected dub   (dub = min weight Z-logical found by Lee-Brickell p<=2; abort early if weight<abort)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define W 5
typedef struct{uint64_t w[W];} vec;
static int n,l,m,N;
static inline void vx(vec*a,const vec*b){for(int i=0;i<W;i++)a->w[i]^=b->w[i];}
static inline int gb(const vec*a,int i){return (a->w[i>>6]>>(i&63))&1;}
static inline void sb(vec*a,int i){a->w[i>>6]^=1ULL<<(i&63);}
static inline int wt(const vec*a){int s=0;for(int i=0;i<W;i++)s+=__builtin_popcountll(a->w[i]);return s;}
static uint64_t rs=0x9E3779B97F4A7C15ULL; static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int idx(int i,int j){return ((i%l+l)%l)*m+((j%m+m)%m);}
static vec bestv; static vec HX[160],HZ[160],E[160],H[160],K[320]; static int piv[160];
int main(){
  int t,t2; int A[8][2],B[8][2]; long iters; int abortw;
  while(scanf("%d %d %d %d",&l,&m,&t,&t2)==4){
    for(int i=0;i<t;i++)scanf("%d %d",&A[i][0],&A[i][1]);
    for(int i=0;i<t2;i++)scanf("%d %d",&B[i][0],&B[i][1]);
    scanf("%ld %d",&iters,&abortw);
    N=l*m;n=2*N; memset(HX,0,sizeof HX);memset(HZ,0,sizeof HZ);
    for(int i=0;i<l;i++)for(int j=0;j<m;j++){int r=i*m+j;
      for(int q=0;q<t;q++){sb(&HX[r],idx(i+A[q][0],j+A[q][1]));sb(&HZ[r],N+idx(i-A[q][0],j-A[q][1]));}
      for(int q=0;q<t2;q++){sb(&HX[r],N+idx(i+B[q][0],j+B[q][1]));sb(&HZ[r],idx(i-B[q][0],j-B[q][1]));}}
    // connectivity of Tanner graph (X checks + Z checks + qubits) via union-find
    int par[1000]; for(int i=0;i<n+2*N;i++)par[i]=i;
    #define FIND(x) ({int _x=(x);while(par[_x]!=_x){par[_x]=par[par[_x]];_x=par[_x];}_x;})
    for(int r=0;r<N;r++)for(int q=0;q<n;q++){ if(gb(&HX[r],q)){int a=FIND(n+r),b=FIND(q);par[a]=b;} if(gb(&HZ[r],q)){int a=FIND(n+N+r),b=FIND(q);par[a]=b;}}
    int comp=0; for(int i=0;i<n+2*N;i++)if(FIND(i)==i)comp++;
    // echelon HZ
    memcpy(E,HZ,N*sizeof(vec)); int rz=0;
    for(int c=0;c<n&&rz<N;c++){int p=-1;for(int r=rz;r<N;r++)if(gb(&E[r],c)){p=r;break;}if(p<0)continue;
      vec tt=E[p];E[p]=E[rz];E[rz]=tt;for(int r=0;r<N;r++)if(r!=rz&&gb(&E[r],c))vx(&E[r],&E[rz]);piv[rz++]=c;}
    // rank HX
    memcpy(H,HX,N*sizeof(vec)); int rx=0;
    for(int c=0;c<n&&rx<N;c++){int p=-1;for(int r=rx;r<N;r++)if(gb(&H[r],c)){p=r;break;}if(p<0)continue;
      vec tt=H[p];H[p]=H[rx];H[rx]=tt;for(int r=0;r<N;r++)if(r!=rx&&gb(&H[r],c))vx(&H[r],&H[rx]);rx++;}
    int k=n-rx-rz; int best=9999;
    if(k>0){
      int perm[320];
      for(long it=0;it<iters&&best>=abortw;it++){
        for(int i=0;i<n;i++)perm[i]=i;
        for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int tt=perm[i];perm[i]=perm[j];perm[j]=tt;}
        memcpy(H,HX,N*sizeof(vec));int pc[160],rk=0;char isp[320]={0};
        for(int kk=0;kk<n&&rk<N;kk++){int c=perm[kk];int p=-1;for(int r=rk;r<N;r++)if(gb(&H[r],c)){p=r;break;}if(p<0)continue;
          vec tt=H[p];H[p]=H[rk];H[rk]=tt;for(int r=0;r<N;r++)if(r!=rk&&gb(&H[r],c))vx(&H[r],&H[rk]);pc[rk++]=c;isp[c]=1;}
        int nf=0,fr[320];for(int kk=0;kk<n;kk++)if(!isp[perm[kk]])fr[nf++]=perm[kk];
        for(int f=0;f<nf;f++){memset(&K[f],0,sizeof(vec));sb(&K[f],fr[f]);for(int r=0;r<rk;r++)if(gb(&H[r],fr[f]))sb(&K[f],pc[r]);}
        for(int a=0;a<nf;a++)for(int b=a;b<nf;b++){vec v=K[a];if(b!=a)vx(&v,&K[b]);
          int w=wt(&v); if(w>=best)continue;
          vec u=v;for(int r=0;r<rz;r++)if(gb(&u,piv[r]))vx(&u,&E[r]);
          if(wt(&u)==0)continue; best=w; memcpy(&bestv,&v,sizeof v);}
      }
    }
    printf("%d %d %d",k,comp,best); for(int i=0;i<n;i++) if(gb(&bestv,i)) printf(" %d",i); printf("\n"); fflush(stdout);
  }
}
