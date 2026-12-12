#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define NM 650
static int n,x[NM+1],Ld[NM+1],off[NM+2],nk[NM+1];
static int SS[5000]; static long long T[NM+1],dl[NM+1];
static int divs[NM+1][32],ndiv[NM+1];
static long long Ecur,bestE; static int bestx[NM+1];
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static long long recompute(void){long long e=0;for(int d=1;d<=n;d++){int L=Ld[d],s=0,o=off[d];for(int i=1;i<=L;i++){s+=x[d*i];e+=(long long)s*s;}int suf=0;for(int i=L;i>=1;i--){suf+=s;/*placeholder*/break;} }
 // full recompute below
 return e;}
static long long recompute2(void){long long e=0;int P[5000];for(int d=1;d<=n;d++){int L=Ld[d],s=0,o=off[d];for(int i=1;i<=L;i++){s+=x[d*i];P[o+i]=s;e+=(long long)s*s;}int suf=0;for(int i=L;i>=1;i--){suf+=P[o+i];SS[o+i]=suf;}}return e;}
static void initT(void){for(int k=1;k<=n;k++){long long t=0;for(int i=0;i<ndiv[k];i++){int d=divs[k][i];t+=SS[off[d]+k/d];}T[k]=t;dl[k]=4LL*nk[k]-4LL*x[k]*t;}}
static long long applyflip(int k0){
  long long dE=dl[k0]; int xk=x[k0];
  for(int t=0;t<ndiv[k0];t++){int d=divs[k0][t],j0=k0/d,L=Ld[d],o=off[d];int dec0=2*xk*(L-j0+1);
    for(int i=1;i<=j0;i++){SS[o+i]-=dec0;T[d*i]-=dec0;}
    for(int i=j0+1;i<=L;i++){int dd=2*xk*(L-i+1);SS[o+i]-=dd;T[d*i]-=dd;}}
  x[k0]=-xk;
  for(int t=0;t<ndiv[k0];t++){int d=divs[k0][t],L=Ld[d];for(int i=1;i<=L;i++){int j=d*i;dl[j]=4LL*nk[j]-4LL*x[j]*T[j];}}
  return dE;
}
int main(int argc,char**argv){
  n=atoi(argv[1]); double tl=atof(argv[2]); int seed=atoi(argv[3]);
  for(int d=1;d<=n;d++)Ld[d]=n/d;
  int o=1;for(int d=1;d<=n;d++){off[d]=o;o+=Ld[d]+1;}
  for(int k=1;k<=n;k++){ndiv[k]=0;for(int d=1;d<=k;d++)if(k%d==0)divs[k][ndiv[k]++]=d;}
  for(int k=1;k<=n;k++){int s=0;for(int t=0;t<ndiv[k];t++){int d=divs[k][t];s+=Ld[d]-k/d+1;}nk[k]=s;}
  srand(seed);
  int lb=0;for(int d=1;d<=n;d++)lb+=(Ld[d]+1)/2;
  double t0=now();
  bestE=1LL<<60;
  int tenure=(n/26)+8; int runlen=20000;
  int first=1;
  while(now()-t0<tl){
    if(first){for(int i=1;i<=n;i++)x[i]=(rand()&1)?1:-1;first=0;}
    else {memcpy(x,bestx,sizeof(int)*(n+1)); int q=1+rand()%8; for(int t=0;t<q;t++)x[1+rand()%n]*=-1;}
    Ecur=recompute2();initT();
    long long it=0; static long long tabu[NM+1]; memset(tabu,0,sizeof(tabu));
    for(int step=0;step<runlen;step++){
      long long bd=1LL<<60;int bk=-1;
      for(int k=1;k<=n;k++){if(tabu[k]>it&&Ecur+dl[k]>=bestE)continue; if(dl[k]<bd){bd=dl[k];bk=k;}}
      if(bk<0){for(int k=1;k<=n;k++)if(dl[k]<bd){bd=dl[k];bk=k;}}
      Ecur+=applyflip(bk);it++;
      tabu[bk]=it+tenure+(rand()%5);
      if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(n+1));}
    }
  }
  printf("n=%d lb=%d best=%lld ratio=%.3f\n",n,lb,bestE,(double)bestE/lb);
  FILE*f=fopen("last.txt","w");for(int i=1;i<=n;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
