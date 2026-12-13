#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
static int x[N+1],Ld[N+1],off[N+2],nk[N+1];
static int SS[5000]; static long long T[N+1],dl[N+1];
static int divs[N+1][32],ndiv[N+1];
static long long Ecur,bestE; static int bestx[N+1];
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static long long recompute2(void){long long e=0;int P[5000];for(int d=1;d<=N;d++){int L=Ld[d],s=0,o=off[d];for(int i=1;i<=L;i++){s+=x[d*i];P[o+i]=s;e+=(long long)s*s;}int suf=0;for(int i=L;i>=1;i--){suf+=P[o+i];SS[o+i]=suf;}}return e;}
static void initT(void){for(int k=1;k<=N;k++){long long t=0;for(int i=0;i<ndiv[k];i++){int d=divs[k][i];t+=SS[off[d]+k/d];}T[k]=t;dl[k]=4LL*nk[k]-4LL*x[k]*t;}}
static long long applyflip(int k0){
  long long dE=dl[k0]; int xk=x[k0];
  for(int t=0;t<ndiv[k0];t++){int d=divs[k0][t],j0=k0/d,L=Ld[d],o=off[d];int dec0=2*xk*(L-j0+1);
    for(int i=1;i<=j0;i++){SS[o+i]-=dec0;T[d*i]-=dec0;}
    for(int i=j0+1;i<=L;i++){int dd=2*xk*(L-i+1);SS[o+i]-=dd;T[d*i]-=dd;}}
  x[k0]=-xk;
  for(int t=0;t<ndiv[k0];t++){int d=divs[k0][t],L=Ld[d];for(int i=1;i<=L;i++){int j=d*i;dl[j]=4LL*nk[j]-4LL*x[j]*T[j];}}
  return dE;
}
static void save(const char*path,int*v){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tg=atof(argv[1]), tt=atof(argv[2]); srand(atoi(argv[3])); const char*out=argv[4];
  for(int d=1;d<=N;d++)Ld[d]=N/d;
  int o=1;for(int d=1;d<=N;d++){off[d]=o;o+=Ld[d]+1;}
  for(int k=1;k<=N;k++){for(int d=1;d<=k;d++)if(k%d==0)divs[k][ndiv[k]++]=d;}
  for(int k=1;k<=N;k++){int s=0;for(int t=0;t<ndiv[k];t++){int d=divs[k][t];s+=Ld[d]-k/d+1;}nk[k]=s;}
  double t0=now(); bestE=1LL<<60; long long trials=0;
  int p[651];
  while(now()-t0<tg){
    double sigma=0.25*pow(2.0,(double)(rand()%7));
    for(int d=1;d<=N;d++)p[d]=0;
    for(int i=1;i<=N;i++){
      long long s=0; for(int t=0;t<ndiv[i];t++) s+=p[divs[i][t]];
      double nz=((double)rand()/RAND_MAX-0.5)*2.0*sigma;
      int v=((double)s+nz>0)?-1:1;
      x[i]=v; for(int t=0;t<ndiv[i];t++) p[divs[i][t]]+=v;
    }
    long long e=0;
    for(int d=1;d<=N;d++){long long t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=t*t;}}
    trials++;
    if(e<bestE){bestE=e;memcpy(bestx,x,sizeof(x));save(out,bestx);}
  }
  fprintf(stderr,"greedy best=%lld trials=%lld\n",bestE,trials);
  if(tt>0.05){
    double t1=now(); long long it=0; int tenure=25; int runlen=40000;
    memcpy(x,bestx,sizeof(x)); Ecur=recompute2(); initT();
    while(now()-t1<tt){
      static long long tabu[N+1]; memset(tabu,0,sizeof(tabu));
      for(int step=0;step<runlen;step++){
        long long bd=1LL<<60;int bk=-1;
        for(int k=1;k<=N;k++){if(tabu[k]>it&&Ecur+dl[k]>=bestE)continue; if(dl[k]<bd){bd=dl[k];bk=k;}}
        if(bk<0){for(int k=1;k<=N;k++)if(dl[k]<bd){bd=dl[k];bk=k;}}
        Ecur+=applyflip(bk);it++; tabu[bk]=it+tenure+(rand()%5);
        if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));save(out,bestx);}
      }
      memcpy(x,bestx,sizeof(x)); Ecur=recompute2(); initT();
      int q=1+rand()%8; for(int t=0;t<q;t++){int k=1+rand()%N;Ecur+=applyflip(k);}
    }
  }
  fprintf(stderr,"final E=%lld\n",bestE);
  return 0;
}
