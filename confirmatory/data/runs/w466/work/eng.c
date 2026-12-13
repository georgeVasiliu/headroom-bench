#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], Ld[N+1], off[N+2], nk[N+1];
static int P[5000], SS[5000];
static int divs[N+1][32], ndiv[N+1];
static long long Ecur, bestE;
static int bestx[N+1];
static int spf[N+1], primes[N], np;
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
static inline void flipk(int k0){
  int xk=x[k0]; int *dv=divs[k0];
  for(int t=0;t<ndiv[k0];t++){
    int d=dv[t], j0=k0/d, L=Ld[d], o=off[d];
    int dec0=2*xk*(L-j0+1);
    for(int i=1;i<=j0;i++) SS[o+i]-=dec0;
    for(int i=j0+1;i<=L;i++) SS[o+i]-=2*xk*(L-i+1);
  }
  x[k0]=-xk;
}
static inline long long delta(int k){
  long long T=0; int *dv=divs[k];
  for(int t=0;t<ndiv[k];t++){int d=dv[t];T+=SS[off[d]+k/d];}
  return 4LL*nk[k]-4LL*x[k]*T;
}
static void descend(void){
  for(;;){
    long long bd=0; int bk=-1;
    for(int k=1;k<=N;k++){long long dk=delta(k); if(dk<bd){bd=dk;bk=k;}}
    if(bk<0)break;
    flipk(bk); Ecur+=bd;
  }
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
int main(int argc,char**argv){
  // mode: ils <initfile> <seconds> <seed> <out>
  const char*mode=argv[1];
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  int o=1; for(int d=1;d<=N;d++){off[d]=o; o+=Ld[d]+1;}
  for(int k=1;k<=N;k++)for(int d=1;d<=k;d++)if(k%d==0)divs[k][ndiv[k]++]=d;
  for(int k=1;k<=N;k++){int s=0;for(int t=0;t<ndiv[k];t++){int d=divs[k][t];s+=Ld[d]-k/d+1;}nk[k]=s;}
  for(int i=2;i<=N;i++)if(!spf[i]){spf[i]=i;primes[np++]=i;for(int j=i*i;j<=N;j+=i)if(!spf[j])spf[j]=i;}
  srand(atoi(argv[3]));
  if(strcmp(mode,"ils")==0){
    readinit(argv[2]);
    double tl=atof(argv[4]); const char*out=argv[5];
    Ecur=recompute(); memcpy(bestx,x,sizeof(x)); bestE=Ecur; savebest(out);
    fprintf(stderr,"start E=%lld\n",Ecur);
    double t0=now(); long long iters=0; int fails=0;
    while(now()-t0<tl){
      // restore best
      memcpy(x,bestx,sizeof(x)); Ecur=recompute();
      int qmax = (fails>200)? 20 : 8;
      int q=1+rand()%qmax;
      for(int t=0;t<q;t++){int k=1+rand()%N; Ecur+=delta(k); flipk(k);}
      descend();
      { long long chk=recompute(); if(chk!=Ecur){fprintf(stderr,"MISMATCH %lld %lld\n",Ecur,chk); return 1;} }
      iters++;
      if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(x));savebest(out);fails=0;
        fprintf(stderr,"%.1fs it=%lld E=%lld\n",now()-t0,iters,bestE);}
      else fails++;
    }
    fprintf(stderr,"final E=%lld iters=%lld\n",bestE,iters);
  }
  return 0;
}
