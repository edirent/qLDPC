// Lee-Brickell ISD for low-weight Z-logicals of BB code: ker(HX) \ row(HZ)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define W 5
typedef struct{uint64_t w[W];} vec;
int n,l,m,N;
static inline void vx(vec*a,const vec*b){for(int i=0;i<W;i++)a->w[i]^=b->w[i];}
static inline int gb(const vec*a,int i){return (a->w[i>>6]>>(i&63))&1;}
static inline void sb(vec*a,int i){a->w[i>>6]|=1ULL<<(i&63);}
static inline int wt(const vec*a){int s=0;for(int i=0;i<W;i++)s+=__builtin_popcountll(a->w[i]);return s;}
uint64_t rs=88172645463325252ULL; static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int idx(int i,int j){return ((i%l+l)%l)*m+((j%m+m)%m);}
int main(int argc,char**argv){
  int which=atoi(argv[1]); long iters=atol(argv[2]); int target=atoi(argv[3]); rs^=atoi(argv[4])*2654435761ULL;
  int A[3][2],B[3][2];
  if(which==144){l=12;m=6;int a[3][2]={{3,0},{0,1},{0,2}},b[3][2]={{0,3},{1,0},{2,0}};memcpy(A,a,sizeof a);memcpy(B,b,sizeof b);}
  else {l=12;m=12;int a[3][2]={{3,0},{0,2},{0,7}},b[3][2]={{0,3},{1,0},{2,0}};memcpy(A,a,sizeof a);memcpy(B,b,sizeof b);}
  N=l*m;n=2*N;
  // HX rows: (A shift, B shift); HZ rows: (B^T, A^T)
  vec*HX=calloc(N,sizeof(vec)),*HZ=calloc(N,sizeof(vec));
  for(int i=0;i<l;i++)for(int j=0;j<m;j++){int r=i*m+j;
    for(int t=0;t<3;t++){sb(&HX[r],idx(i+A[t][0],j+A[t][1]));sb(&HX[r],N+idx(i+B[t][0],j+B[t][1]));
      sb(&HZ[r],idx(i-B[t][0],j-B[t][1]));sb(&HZ[r],N+idx(i-A[t][0],j-A[t][1]));}}
  // echelon HZ for membership
  vec*E=malloc(N*sizeof(vec));int piv[400],rz=0;memcpy(E,HZ,N*sizeof(vec));
  for(int c=0;c<n&&rz<N;c++){int p=-1;for(int r=rz;r<N;r++)if(gb(&E[r],c)){p=r;break;}if(p<0)continue;
    vec t=E[p];E[p]=E[rz];E[rz]=t;for(int r=0;r<N;r++)if(r!=rz&&gb(&E[r],c))vx(&E[r],&E[rz]);piv[rz++]=c;}
  // kernel basis of HX: echelon HX, free columns
  vec*H=malloc(N*sizeof(vec));int perm[600];
  for(long it=0;it<iters;it++){
    for(int i=0;i<n;i++)perm[i]=i;
    for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    memcpy(H,HX,N*sizeof(vec));int pc[400],rk=0;char isp[600]={0};
    for(int k=0;k<n&&rk<N;k++){int c=perm[k];int p=-1;for(int r=rk;r<N;r++)if(gb(&H[r],c)){p=r;break;}if(p<0)continue;
      vec t=H[p];H[p]=H[rk];H[rk]=t;for(int r=0;r<N;r++)if(r!=rk&&gb(&H[r],c))vx(&H[r],&H[rk]);pc[rk++]=c;isp[c]=1;}
    int fr[600],nf=0;for(int k=0;k<n;k++)if(!isp[perm[k]])fr[nf++]=perm[k];
    vec*K=malloc(nf*sizeof(vec));
    for(int f=0;f<nf;f++){memset(&K[f],0,sizeof(vec));sb(&K[f],fr[f]);for(int r=0;r<rk;r++)if(gb(&H[r],fr[f]))sb(&K[f],pc[r]);}
    for(int a=0;a<nf;a++)for(int b=a;b<nf;b++){vec v=K[a];if(b!=a)vx(&v,&K[b]);
      if(wt(&v)>target)continue;
      vec u=v;for(int r=0;r<rz;r++)if(gb(&u,piv[r]))vx(&u,&E[r]);
      if(wt(&u)==0)continue;
      printf("%d",wt(&v));for(int i=0;i<n;i++)if(gb(&v,i))printf(" %d",i);printf("\n");}
    free(K);
  }
}
