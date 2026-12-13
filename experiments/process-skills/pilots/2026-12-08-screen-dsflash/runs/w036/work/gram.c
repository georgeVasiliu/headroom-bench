#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 23
typedef long long ll;
static int M[N][N],G[N][N];
static ll bestdet=-1; static int bdM[N][N];
static int bestf=1<<30; static int bfM[N][N];
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static ll exact_det(const int A[N][N]){
  static __int128 a[N][N]; int i,j,k; int sign=1; __int128 prev=1;
  for(i=0;i<N;i++)for(j=0;j<N;j++)a[i][j]=A[i][j];
  for(k=0;k<N-1;k++){
    if(a[k][k]==0){int p=-1;for(i=k+1;i<N;i++)if(a[i][k]!=0){p=i;break;}
      if(p<0)return 0;
      for(j=0;j<N;j++){__int128 t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;} sign=-sign;}
    for(i=k+1;i<N;i++)for(j=k+1;j<N;j++)a[i][j]=(a[i][j]*a[k][k]-a[i][k]*a[k][j])/prev;
    prev=a[k][k];}
  return (ll)(a[N-1][N-1]*sign);
}
static void outmat(const char*fn,const int A[N][N]){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",A[i][j]);fprintf(f,"\n");}
  fclose(f);
}
static void updG(void){for(int i=0;i<N;i++)for(int j=0;j<N;j++){int s=0;for(int k=0;k<N;k++)s+=M[i][k]*M[j][k];G[i][j]=s;}}
static int costf(void){int s=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int d=G[i][j]-1;s+=d*d;}return s;}
static void consider(void){
  int f=costf();
  if(f<bestf){bestf=f;memcpy(bfM,M,sizeof(M));char nm[64];sprintf(nm,"gram_f%d.txt",f);outmat(nm,M);outmat("gram_best.txt",M);
    fprintf(stderr,"f=%d\n",f);}
  if(f<=24){ ll d=exact_det(M); if(d<0)d=-d; if(d>bestdet){bestdet=d;memcpy(bdM,M,sizeof(M));outmat("gram_det.txt",M);
    fprintf(stderr,"  det=%lld (%.4f*22^11.5) at f=%d\n",d,(double)d/pow(22.0,11.5),f);} }
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):30.0;
  rs=argc>2?strtoull(argv[2],0,10):12345; rs^=0xABCDEF0123456789ULL;
  double t0=now();
  int tabu[N][N];
  while(now()-t0<tlim){
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)M[i][j]=(i==j)?0:((rnd()&1)?1:-1);
    updG(); memset(tabu,0,sizeof(tabu));
    int f=costf();
    for(long it=1;now()-t0<tlim;it++){
      int bf=f,bi=-1,bj=-1;
      for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
        int delta=-2*M[i][j]; int nf=f;
        for(int k=0;k<N;k++)if(k!=i){int g=G[i][k]+delta*M[k][j];int d1=g-1,d0=G[i][k]-1;nf+=d1*d1-d0*d0;}
        int isT=tabu[i][j]>(int)it;
        if(isT&&nf>=f)continue;
        if(bi<0||nf<bf||(nf==bf&&rndi(3)==0)){bf=nf;bi=i;bj=j;}
      }
      if(bi<0)break;
      /* apply */
      int delta=-2*M[bi][bj];
      for(int k=0;k<N;k++)if(k!=bi)G[bi][k]=G[k][bi]=G[bi][k]+delta*M[k][bj];
      M[bi][bj]=-M[bi][bj];
      f=bf; tabu[bi][bj]=(int)it+3+rndi(10);
      if(it%200==0){ consider(); }
      if(now()-t0>tlim)break;
      if(it%4000==0){ /* kick */ 
        for(int q=0;q<5;q++){int i=rndi(N),j=rndi(N);while(j==i)j=rndi(N);int de=-2*M[i][j];
          for(int k=0;k<N;k++)if(k!=i)G[i][k]=G[k][i]=G[i][k]+de*M[k][j]; M[i][j]=-M[i][j];}
        f=costf();
      }
    }
  }
  consider();
  fprintf(stderr,"bestf=%d bestdet=%lld\n",bestf,bestdet);
  return 0;
}
