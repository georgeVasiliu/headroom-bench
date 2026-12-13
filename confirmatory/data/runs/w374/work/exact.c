#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 200
#define TR 700
static int n;
static int t[MAXN+1];
static int divs[MAXN+1][64], ndiv[MAXN+1];
static int x[MAXN+1], bestx[MAXN+1];
static long long bestE, E;
static long long minf[2*TR+1][MAXN+1];
static clock_t t0;
static double tlim;
static int aborted;
static long long nodes;

static inline long long MF(int tt, int r){
  if(tt<-TR) tt=-TR; if(tt>TR) tt=TR;
  return minf[tt+TR][r];
}

void build_minf(void){
  for(int tt=-TR;tt<=TR;tt++) minf[tt+TR][0]=0;
  for(int r=1;r<=MAXN;r++)
    for(int tt=-TR;tt<=TR;tt++){
      long long a,b;
      long long v1=(long long)(tt+1)*(tt+1), v2=(long long)(tt-1)*(tt-1);
      a=v1+((tt+1<=TR)?minf[tt+1+TR][r-1]:minf[TR][r-1]);
      b=v2+((tt-1>=-TR)?minf[tt-1+TR][r-1]:minf[0][r-1]);
      minf[tt+TR][r]= a<b?a:b;
    }
}

long long bound(int p){ // lower bound on remaining cost after positions 1..p-1 assigned
  long long s=0;
  for(int d=1;d<=n;d++){
    int done=(p-1)/d; int r=n/d-done;
    if(r>0) s+=MF(t[d],r);
  }
  return s;
}

void dfs(int p){
  if(aborted) return;
  if((++nodes & 0xFFFFF)==0){
    if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlim) aborted=1;
  }
  if(p>n){ if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); } return; }
  int dv[64],nd=0;
  for(int d=1; d<=p; d++) if(p%d==0) dv[nd++]=d;
  for(int s=1;s>=-1;s-=2){
    long long delta=0;
    for(int j=0;j<nd;j++){ int d=dv[j]; int v=t[d]+s; delta+=(long long)v*v; }
    if(E+delta>=bestE) continue;
    for(int j=0;j<nd;j++) t[dv[j]]+=s;
    x[p]=s; E+=delta;
    if(E+bound(p+1)<bestE) dfs(p+1);
    E-=delta;
    for(int j=0;j<nd;j++) t[dv[j]]-=s;
  }
}

int main(int argc,char**argv){
  n=atoi(argv[1]); tlim=argc>2?atof(argv[2]):10.0;
  build_minf();
  for(int d=1;d<=n;d++) ndiv[d]=0;
  for(int d=1;d<=n;d++) for(int p=d;p<=n;p+=d) divs[p][ndiv[p]++]=d;
  bestE=(long long)1<<62; E=0; memset(t,0,sizeof(t)); nodes=0;
  t0=clock();
  dfs(1);
  long long LB=0; for(int d=1;d<=n;d++){ int k=n/d; LB+=(k+1)/2; }
  printf("n=%d bestE=%lld LB=%lld ratio=%.3f aborted=%d nodes=%lld seq=",n,bestE,LB,(double)bestE/LB,aborted,nodes);
  if(!aborted){ for(int i=1;i<=n;i++) putchar(bestx[i]>0?'+':'-'); }
  printf("\n");
  return 0;
}
