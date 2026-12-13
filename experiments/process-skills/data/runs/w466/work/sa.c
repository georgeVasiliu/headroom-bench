#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
static int x[N+1], Ld[N+1], off[N+2], nk[N+1];
static int P[5000], SS[5000];
static int divs[N+1][32], ndiv[N+1];
static long long T[N+1], dl[N+1];
static long long Ecur, bestE;
static int bestx[N+1];
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static long long recompute(void){
  long long e=0;
  for(int d=1;d<=N;d++){
    int L=Ld[d], s=0, o=off[d];
    for(int i=1;i<=L;i++){s+=x[d*i];P[o+i]=s;e+=(long long)s*s;}
    int suf=0;
    for(int i=L;i>=1;i--){suf+=P[o+i];SS[o+i]=suf;}
  }
  return e;
}
static void initT(void){
  for(int k=1;k<=N;k++){
    long long t=0; int *dv=divs[k];
    for(int i=0;i<ndiv[k];i++){int d=dv[i];t+=SS[off[d]+k/d];}
    T[k]=t; dl[k]=4LL*nk[k]-4LL*x[k]*t;
  }
}
// apply flip of spin k0 ; assumes caller updates E using dl[k0] before call? we do inside
static long long applyflip(int k0){
  long long dE=dl[k0];
  int xk=x[k0]; int *dv=divs[k0];
  // update SS, and T for all multiples of each divisor d
  for(int t=0;t<ndiv[k0];t++){
    int d=dv[t], j0=k0/d, L=Ld[d], o=off[d];
    int dec0=2*xk*(L-j0+1);
    for(int i=1;i<=j0;i++){SS[o+i]-=dec0;}
    for(int i=j0+1;i<=L;i++){SS[o+i]-=2*xk*(L-i+1);}
    // T[d*i] += dSS
    for(int i=1;i<=j0;i++) T[d*i]-=dec0;
    for(int i=j0+1;i<=L;i++) T[d*i]-=2*xk*(L-i+1);
  }
  x[k0]=-xk;
  // recompute dl for affected indices: all multiples of each divisor
  for(int t=0;t<ndiv[k0];t++){
    int d=dv[t], L=Ld[d];
    for(int i=1;i<=L;i++){int j=d*i; dl[j]=4LL*nk[j]-4LL*x[j]*T[j];}
  }
  return dE;
}
static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void readinit(const char*path){
  FILE*f=fopen(path,"r"); int c,i=1;
  while((c=fgetc(f))!=EOF){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
  fclose(f);
}
static double rnd(void){return (rand()+0.5)/2147483648.0;}
int main(int argc,char**argv){
  // mode <init> <seed> <seconds> <out> <tenure> <runlen>
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  int o=1; for(int d=1;d<=N;d++){off[d]=o; o+=Ld[d]+1;}
  for(int k=1;k<=N;k++)for(int d=1;d<=k;d++)if(k%d==0)divs[k][ndiv[k]++]=d;
  for(int k=1;k<=N;k++){int s=0;for(int t=0;t<ndiv[k];t++){int d=divs[k][t];s+=Ld[d]-k/d+1;}nk[k]=s;}
  int MODE=atoi(argv[1]); srand(atoi(argv[3]));
  double tl=atof(argv[4]); const char*out=argv[5];
  int tenure=atoi(argv[6]); int runlen=atoi(argv[7]);
  readinit(argv[2]);
  Ecur=recompute(); initT();
  memcpy(bestx,x,sizeof(x)); bestE=Ecur; savebest(out);
  fprintf(stderr,"start E=%lld\n",Ecur);
  double t0=now(); long long it=0, totit=0; int stall=0;
  static long long tabu[N+1];
  if(MODE==1){ // SA
    double Tstart=atof(argv[8]), Tend=0.05;
    while(now()-t0<tl){
      double frac=(now()-t0)/tl; double T=Tstart*pow(Tend/Tstart,frac);
      for(int step=0;step<200000;step++){
        int k=1+rand()%N;
        long long d=dl[k];
        if(d<=0 || rnd()<exp(-(double)d/T)){
          Ecur+=applyflip(k); it++;
          if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);
            fprintf(stderr,"%.1fs E=%lld\n",now()-t0,bestE);}
        }
      }
    }
    fprintf(stderr,"final E=%lld\n",bestE); return 0;
  }
  while(now()-t0<tl){
    memset(tabu,0,sizeof(tabu));
    long long runE=Ecur;
    for(int step=0;step<runlen;step++){
      long long bd=1LL<<60; int bk=-1;
      for(int k=1;k<=N;k++){
        if(tabu[k]>it && Ecur+dl[k]>=bestE) continue;
        if(dl[k]<bd){bd=dl[k];bk=k;}
      }
      if(bk<0) { // all tabu: pick best anyway
        for(int k=1;k<=N;k++) if(dl[k]<bd){bd=dl[k];bk=k;}
      }
      Ecur+=applyflip(bk);
      it++; totit++;
      tabu[bk]=it+tenure+(rand()%5);
      if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);
        fprintf(stderr,"%.1fs tot=%lld E=%lld\n",now()-t0,totit,bestE);}
    }
    // restart from best with small perturbation
    memcpy(x,bestx,sizeof(x)); Ecur=recompute(); initT();
    int q=1+rand()%6;
    for(int t=0;t<q;t++){int k=1+rand()%N; Ecur+=applyflip(k);}
  }
  fprintf(stderr,"final E=%lld tot=%lld\n",bestE,totit);
  return 0;
}
