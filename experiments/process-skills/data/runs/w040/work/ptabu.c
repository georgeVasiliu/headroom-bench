#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int spf[N+1], primes[200], np, W[N+1];
static int sg[N+1], x[N+1], bx[N+1], T[N+1];
static int plist[N+1][8], pcnt[N+1]; // primes dividing m (indices)
static int tabu[200];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long A[200], B[200]; static int cnt[200];
long long bestE;
void build(void){
  x[1]=1;
  for(int n=2;n<=N;n++) x[n]=sg[spf[n]]*x[n/spf[n]];
  int t=0; for(int m=1;m<=N;m++){ t+=x[m]; T[m]=t; }
}
long long obj(void){ long long e=0; for(int m=1;m<=N;m++) e+=(long long)W[m]*T[m]*T[m]; return e; }
void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
void deltas(long long*d){
  memset(A,0,sizeof(long long)*np); memset(B,0,sizeof(long long)*np); memset(cnt,0,sizeof(int)*np);
  for(int m=1;m<=N;m++){
    for(int t=0;t<pcnt[m];t++){ int idx=plist[m][t]; cnt[idx]+=x[m]; }
    long long Tm=T[m], wm=W[m];
    for(int idx=0;idx<np && primes[idx]<=m;idx++){ int c=cnt[idx]; if(c){ A[idx]+=wm*c*c; B[idx]+=wm*Tm*c; } }
  }
  for(int idx=0;idx<np;idx++) d[idx]=4*(A[idx]-B[idx]);
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1; if(!rs)rs=1;
  long long iters=argc>2?atoll(argv[2]):200000;
  const char*outf=argc>3?argv[3]:"pm.txt";
  int tb=argc>4?atoi(argv[4]):7, tr=argc>5?atoi(argv[5]):10;
  for(int i=2;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int n=2;n<=N;n++) if(spf[n]==n){ primes[np++]=n; }
  for(int m=1;m<=N;m++) W[m]=N/m;
  for(int m=2;m<=N;m++){ int v=m; pcnt[m]=0; while(v>1){ int p=spf[v]; int idx=-1; for(int i=0;i<np;i++) if(primes[i]==p){idx=i;break;} plist[m][pcnt[m]++]=idx; while(v%p==0) v/=p; } }
  // greedy init: all sg=-1 (liouville), then coordinate descent
  for(int i=0;i<np;i++) sg[primes[i]]=-1;
  build(); long long cur=obj();
  // coordinate descent
  for(int pass=0;pass<50;pass++){
    int imp=0;
    for(int idx=0;idx<np;idx++){
      sg[primes[idx]]*=-1; build(); long long v=obj();
      if(v<cur){cur=v;imp=1;} else sg[primes[idx]]*=-1;
    }
    if(!imp) break;
  }
  build(); cur=obj();
  fprintf(stderr,"cd init %lld\n",cur);
  bestE=cur; memcpy(bx,x,sizeof x); save(outf);
  long long *d=malloc(sizeof(long long)*np);
  memset(tabu,0,sizeof tabu);
  for(long long it=1;it<=iters;it++){
    deltas(d);
    int bi=-1; long long bd=1LL<<62;
    for(int idx=0;idx<np;idx++){
      if(tabu[idx]>=it && cur+d[idx]>=bestE) continue;
      if(d[idx]<bd){ bd=d[idx]; bi=idx; }
    }
    if(bi<0){ for(int idx=0;idx<np;idx++) if(d[idx]<bd){bd=d[idx];bi=idx;} }
    sg[primes[bi]]*=-1; build(); cur+=bd;
    { long long chk=obj(); if(chk!=cur){ cur=chk; } }
    tabu[bi]=it+tb+(int)(rnd()%tr);
    if(cur<bestE){ bestE=cur; memcpy(bx,x,sizeof x); save(outf); fprintf(stderr,"it %lld best %lld\n",it,bestE); }
  }
  printf("best %lld\n",bestE);
  return 0;
}
