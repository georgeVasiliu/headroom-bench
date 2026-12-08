#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 23
typedef long long ll;
static int M[N][N],gM[N][N]; static double invm[N][N],dcur; static ll gbest=-1;
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static ll exact_det(const int A[N][N]){
  static __int128 a[N][N]; int i,j,k; int sign=1; __int128 prev=1;
  for(i=0;i<N;i++)for(j=0;j<N;j++)a[i][j]=A[i][j];
  for(k=0;k<N-1;k++){
    if(a[k][k]==0){int p=-1;for(i=k+1;i<N;i++)if(a[i][k]!=0){p=i;break;}
      if(p<0)return 0; for(j=0;j<N;j++){__int128 t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;} sign=-sign;}
    for(i=k+1;i<N;i++)for(j=k+1;j<N;j++)a[i][j]=(a[i][j]*a[k][k]-a[i][k]*a[k][j])/prev;
    prev=a[k][k];}
  return (ll)(a[N-1][N-1]*sign);
}
static int invdet(const int A[N][N],double out[N][N],double*detout){
  double a[N][2*N],t; int i,j,k,p;
  for(i=0;i<N;i++){for(j=0;j<N;j++)a[i][j]=(double)A[i][j];for(j=0;j<N;j++)a[i][N+j]=(i==j)?1.0:0.0;}
  double d=1.0; int sign=1;
  for(k=0;k<N;k++){p=-1;double bv=1e-9;
    for(i=k;i<N;i++){double v=fabs(a[i][k]);if(v>bv){bv=v;p=i;}}
    if(p<0)return 0;
    if(p!=k){for(j=0;j<2*N;j++){t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}sign=-sign;}
    d*=a[k][k]; t=a[k][k];
    for(j=0;j<2*N;j++)a[k][j]/=t;
    for(i=0;i<N;i++){if(i==k)continue;double f=a[i][k];if(f!=0.0)for(j=0;j<2*N;j++)a[i][j]-=f*a[k][j];}}
  for(i=0;i<N;i++)for(j=0;j<N;j++)out[i][j]=a[i][N+j];
  *detout=d*sign; return 1;
}
static void outmat(const char*fn,const int A[N][N]){FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",A[i][j]);fprintf(f,"\n");}fclose(f);}
static void trybest(void){
  ll v=exact_det(M); if(v<0)v=-v;
  if(v>gbest){gbest=v;memcpy(gM,M,sizeof(M));outmat("best.txt",gM);char nm[64];sprintf(nm,"sol_%lld.txt",v);outmat(nm,gM);
    fprintf(stderr,"best %lld (%.4f*22^11.5)\n",v,(double)v/pow(22.0,11.5));}
}
static void applyf(int i,int j){
  double delta=-2.0*(double)M[i][j]; double u[N],v[N],den; int k,l;
  for(k=0;k<N;k++)u[k]=invm[k][i];
  for(l=0;l<N;l++)v[l]=invm[j][l];
  den=1.0+delta*invm[j][i]; double fac=delta/den;
  for(k=0;k<N;k++){double uk=u[k]*fac;for(l=0;l<N;l++)invm[k][l]-=uk*v[l];}
  dcur*=den; M[i][j]=-M[i][j];
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):30.0; rs=argc>2?strtoull(argv[2],0,10):1; rs^=0x123456789ULL;
  double t0=now(); int tabu[N][N]; long iters=0;
  int have=0;
  {FILE*f=fopen("best.txt","r");
   if(f){int ok=1;for(int i=0;i<N&&ok;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&M[i][j])!=1){ok=0;break;} fclose(f); if(ok){have=1;trybest();}}}
  while(now()-t0<tlim){
    if(!have||(rnd()%4==0)){
      for(int i=0;i<N;i++)for(int j=0;j<N;j++)M[i][j]=(i==j)?0:((rnd()&1)?1:-1);
    } else { memcpy(M,gM,sizeof(M));
      int k=2+rndi(10); for(int q=0;q<k;q++){int i=rndi(N),j=rndi(N);while(j==i)j=rndi(N);M[i][j]=-M[i][j];} }
    have=1;
    if(!invdet(M,invm,&dcur))continue;
    memset(tabu,0,sizeof(tabu));
    int stagn=0; double bestabs=fabs(dcur);
    for(long it=1;;it++){
      double babs=-1; int bi=-1,bj=-1;
      double cur=fabs(dcur);
      for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
        double nd=fabs(dcur*(1.0-2.0*(double)M[i][j]*invm[j][i]));
        int isT=tabu[i][j]>(int)it;
        if(isT && nd<=bestabs) continue;     /* aspiration: allow if beats run best */
        if(nd>babs){babs=nd;bi=i;bj=j;}
      }
      if(bi<0){ for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
          double nd=fabs(dcur*(1.0-2.0*(double)M[i][j]*invm[j][i]));
          if(nd>babs){babs=nd;bi=i;bj=j;}} }
      if(bi<0)break;
      applyf(bi,bj); tabu[bi][bj]=(int)it+4+rndi(10);
      if(babs>bestabs){bestabs=babs;stagn=0;} else stagn++;
      if(it%32==0){ double d; if(!invdet(M,invm,&d))break; dcur=d; trybest(); }
      iters++;
      if(stagn>2500){ break; }
      if(now()-t0>tlim)break;
    }
    if(now()-t0>tlim)break;
  }
  trybest();
  fprintf(stderr,"iters=%ld final=%lld\n",iters,gbest);
  return 0;
}
