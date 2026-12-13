#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 23
typedef long long ll;
static int M[N][N], bestM[N][N];
static double invm[N][N], dcur;
static ll best=-1;
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

static ll exact_det(const int A[N][N]){
  static __int128 a[N][N];
  int i,j,k; int sign=1; __int128 prev=1;
  for(i=0;i<N;i++)for(j=0;j<N;j++)a[i][j]=A[i][j];
  for(k=0;k<N-1;k++){
    if(a[k][k]==0){int p=-1;for(i=k+1;i<N;i++)if(a[i][k]!=0){p=i;break;}
      if(p<0)return 0;
      for(j=0;j<N;j++){__int128 t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}
      sign=-sign;}
    for(i=k+1;i<N;i++)for(j=k+1;j<N;j++)
      a[i][j]=(a[i][j]*a[k][k]-a[i][k]*a[k][j])/prev;
    prev=a[k][k];
  }
  return (ll)(a[N-1][N-1]*sign);
}
static int invert(const int A[N][N],double out[N][N],double*det){
  double a[N][2*N],t; int i,j,k,p;
  for(i=0;i<N;i++){for(j=0;j<N;j++)a[i][j]=(double)A[i][j];for(j=0;j<N;j++)a[i][N+j]=(i==j)?1.0:0.0;}
  int sign=1;
  for(k=0;k<N;k++){
    p=-1;double bv=1e-9;
    for(i=k;i<N;i++){double v=fabs(a[i][k]);if(v>bv){bv=v;p=i;}}
    if(p<0)return 0;
    if(p!=k){for(j=0;j<2*N;j++){t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}sign=-sign;}
    t=a[k][k];
    for(j=0;j<2*N;j++)a[k][j]/=t;
    for(i=0;i<N;i++){if(i==k)continue;double f=a[i][k];if(f!=0.0)for(j=0;j<2*N;j++)a[i][j]-=f*a[k][j];}
  }
  double d=sign; for(k=0;k<N;k++)d*=1.0; /* placeholder */
  /* recompute det from pivots: we normalized so use product of original pivots */
  return 1;
}
/* better: compute inverse + det together (no normalization bookkeeping lost) */
static int invdet(const int A[N][N],double out[N][N],double*detout){
  double a[N][2*N],t; int i,j,k,p;
  for(i=0;i<N;i++){for(j=0;j<N;j++)a[i][j]=(double)A[i][j];for(j=0;j<N;j++)a[i][N+j]=(i==j)?1.0:0.0;}
  double d=1.0; int sign=1;
  for(k=0;k<N;k++){
    p=-1;double bv=1e-9;
    for(i=k;i<N;i++){double v=fabs(a[i][k]);if(v>bv){bv=v;p=i;}}
    if(p<0)return 0;
    if(p!=k){for(j=0;j<2*N;j++){t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}sign=-sign;}
    d*=a[k][k];
    t=a[k][k];
    for(j=0;j<2*N;j++)a[k][j]/=t;
    for(i=0;i<N;i++){if(i==k)continue;double f=a[i][k];if(f!=0.0)for(j=0;j<2*N;j++)a[i][j]-=f*a[k][j];}
  }
  for(i=0;i<N;i++)for(j=0;j<N;j++)out[i][j]=a[i][N+j];
  *detout=d*sign;
  return 1;
}
static void savebest(ll v){
  char name[128]; FILE*f;
  sprintf(name,"sol_%lld.txt",v);
  f=fopen(name,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",bestM[i][j]);fprintf(f,"\n");}
  fclose(f);
  f=fopen("best.txt","w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",bestM[i][j]);fprintf(f,"\n");}
  fclose(f);
  fprintf(stderr,"new best %lld  (%.6f * 22^11.5)\n",v,(double)v/pow(22.0,11.5));
}
static void checkbest(int steps){
  ll v=exact_det(M); if(v<0)v=-v;
  if(v>best){best=v;memcpy(bestM,M,sizeof(M));savebest(v);}
  (void)steps;
}
static void apply(int i,int j){
  double delta=-2.0*(double)M[i][j];
  double u[N],v[N],den; int k,l;
  for(k=0;k<N;k++)u[k]=invm[k][i];
  for(l=0;l<N;l++)v[l]=invm[j][l];
  den=1.0+delta*invm[j][i];
  double fac=delta/den;
  for(k=0;k<N;k++){double uk=u[k]*fac;for(l=0;l<N;l++)invm[k][l]-=uk*v[l];}
  dcur*=den;
  M[i][j]=-M[i][j];
}
static void randinit(void){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)M[i][j]=(i==j)?0:((rnd()&1)?1:-1);
}
static int startstate(void){
  double d;
  if(!invdet(M,invm,&d))return 0;
  dcur=d; return 1;
}
static int descent(int *steps){
  for(;;){
    double babs=fabs(dcur); int bi=-1,bj=-1; double btie=-1;int ties=0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
      double delta=-2.0*(double)M[i][j];
      double nd=fabs(dcur*(1.0+delta*invm[j][i]));
      if(nd>babs*(1.0+1e-12)){babs=nd;bi=i;bj=j;btie=-1;ties=0;}
      else if(bi<0 && fabs(nd-fabs(dcur))<=fabs(dcur)*1e-12){ if(rndi(++ties)==0){bi=i;bj=j;btie=1;} }
    }
    if(bi<0)break;
    apply(bi,bj); (*steps)++;
    if((*steps)%128==0){double d;if(!invdet(M,invm,&d))return 0;dcur=d;}
  }
  return 1;
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):60.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(rs==0)rs=12345;
  rs^=0x9E3779B97F4A7C15ULL;
  double t0=now();
  FILE*fl=fopen("seeds.txt","r");
  int seedcnt=0;
  if(fl){ /* read seeds: each 23 lines */
    while(!feof(fl)){
      int ok=1;
      for(int i=0;i<N&&ok;i++)for(int j=0;j<N;j++){if(fscanf(fl,"%d",&M[i][j])!=1){ok=0;break;}}
      if(!ok)break;
      seedcnt++;
      if(startstate()){int st=0;descent(&st);checkbest(st);
        for(int r=0;r<400;r++){ int k=1+rndi(6); for(int q=0;q<k;q++){int i=rndi(N),j=rndi(N);while(j==i)j=rndi(N);apply(i,j);} double d; if(!invdet(M,invm,&d))break; dcur=d; st=0; descent(&st); checkbest(st);} }
    }
    fclose(fl);
  }
  long iters=0;
  while(now()-t0<tlimit){
    randinit();
    if(!startstate())continue;
    int st=0;
    if(!descent(&st))continue;
    checkbest(st);
    /* ILS phase from this local opt */
    int fails=0;
    while(fails<60 && now()-t0<tlimit){
      int k=1+rndi(8);
      for(int q=0;q<k;q++){int i=rndi(N),j=rndi(N);while(j==i)j=rndi(N);apply(i,j);}
      double d; if(!invdet(M,invm,&d)){fails++;break;}
      dcur=d; st=0;
      if(!descent(&st)){fails++;continue;}
      ll v=exact_det(M);if(v<0)v=-v;
      if(v>best){best=v;memcpy(bestM,M,sizeof(M));savebest(v);fails=0;}
      else {fails++; /* restore? keep walking */ }
      iters++;
    }
  }
  fprintf(stderr,"done iters=%ld best=%lld\n",iters,best);
  return 0;
}
