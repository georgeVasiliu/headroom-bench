#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>

#define N 100
#define SZ (1<<15)
#define MASK (SZ-1)

static uint64_t kS[SZ]; static int cS[SZ]; static int occS;
static uint64_t kP[SZ]; static int cP[SZ]; static int occP;
static uint64_t A[N];

static inline uint64_t hsh(uint64_t x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31);}

static void addn(uint64_t *K,int *C,int *occ,uint64_t k,int n){
  uint32_t h=(uint32_t)hsh(k)&MASK;
  while(C[h]){ if(K[h]==k){C[h]+=n;return;} h=(h+1)&MASK;}
  K[h]=k;C[h]=n;(*occ)++;
}
static void del1(uint64_t *K,int *C,int *occ,uint64_t k){
  uint32_t h=(uint32_t)hsh(k)&MASK;
  while(C[h]){ if(K[h]==k)break; h=(h+1)&MASK;}
  if(!C[h]){ fprintf(stderr,"del miss\n"); exit(1); }
  if(--C[h]) return;
  C[h]=0;
  uint32_t i=h,j=h;
  for(;;){
    j=(j+1)&MASK;
    if(!C[j]) break;
    uint32_t ideal=(uint32_t)hsh(K[j])&MASK;
    int inr;
    if(i<j) inr=(ideal>i && ideal<=j); else inr=(ideal>i || ideal<=j);
    if(!inr){ K[i]=K[j];C[i]=C[j];C[j]=0;i=j; }
  }
  (*occ)--;
}

static void remVal(uint64_t v){
  for(int j=0;j<N;j++){
    del1(kS,cS,&occS,v+A[j]);
    del1(kP,cP,&occP,v*A[j]);
  }
}
static void addVal(uint64_t v){ /* A already contains v exactly once, at some index */
  for(int j=0;j<N;j++){
    addn(kS,cS,&occS,v+A[j],1);
    addn(kP,cP,&occP,v*A[j],1);
  }
}

static int contains(uint64_t v){ for(int j=0;j<N;j++) if(A[j]==v) return 1; return 0; }

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static inline double rnd(void){ return (double)rand()/((double)RAND_MAX+1.0); }

static uint64_t bestA[N]; static int bestScore;

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fprintf(f,"%llu\n",(unsigned long long)bestA[i]);
  fclose(f);
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 10.0;
  double TS=(argc>5)?atof(argv[5]):2.0, TE=(argc>6)?atof(argv[6]):0.02;
  const char*out = (argc>2)? argv[2] : "best.txt";
  unsigned seedv = (argc>3)? (unsigned)atoi(argv[3]) : 12345;
  srand(seedv);
  /* seed set: A = {2^i * m : i<5, m odd <= 39} */
  int n=0;
  for(int i=0;i<5;i++) for(int m=1;m<=39;m+=2) A[n++]=(uint64_t)m<<i;
  if(argc>4){ /* optional: read seed file */
    FILE*f=fopen(argv[4],"r");
    if(f){ n=0; unsigned long long x; while(n<N && fscanf(f,"%llu",&x)==1) A[n++]=x; fclose(f); if(n!=N){fprintf(stderr,"bad seed\n");return 1;} }
  }
  /* init tables */
  memset(cS,0,sizeof(cS)); memset(cP,0,sizeof(cP)); occS=occP=0;
  for(int i=0;i<N;i++) for(int j=i;j<N;j++){ addn(kS,cS,&occS,A[i]+A[j],1); addn(kP,cP,&occP,A[i]*A[j],1); }
  int cur=occS+occP;
  memcpy(bestA,A,sizeof(A)); bestScore=cur; save(out);
  fprintf(stderr,"init score %d (sums %d prods %d)\n",cur,occS,occP);
  double t0=now();
  long long steps=0;
  while(1){
    double el=now()-t0;
    if(el>tlimit) break;
    double frac=el/tlimit;
    double T=TS*pow(TE/TS,frac);
    steps++;
    int K=1;
    { int r=rand()%1000; if(r<4) K=3; else if(r<5) K=6; }
    int idxs[8]; uint64_t olds[8], ws[8]; int na=0, bad=0;
    for(int t=0;t<K;t++){
      int idx=rand()%N;
      uint64_t old=A[idx], w;
      int mt=rand()%100;
      uint64_t mx=A[0]; for(int j=1;j<N;j++) if(A[j]>mx) mx=A[j];
      if(mt<35){ uint64_t lim=2*mx; if(lim>1000000000ULL) lim=1000000000ULL; w=1+(uint64_t)(rnd()*(double)lim); }
      else if(mt<65){ int d=(int)(rnd()*61)-30; long long v=(long long)old+d; if(v<1)v=1; if(v>1000000000LL)v=1000000000LL; w=(uint64_t)v; }
      else if(mt<85){ int k=1+rand()%3;
        if(rand()%2){ unsigned long long v=(unsigned long long)old; for(int q=0;q<k;q++){ if(v*2<=1000000000ULL) v*=2; } w=v; }
        else { unsigned long long v=(unsigned long long)old; for(int q=0;q<k;q++) v/=2; if(v<1)v=1; w=v; } }
      else { int j=rand()%N; int k=1+rand()%4; unsigned long long v=(unsigned long long)A[j]*(unsigned long long)k; if(v>1000000000ULL) v=1000000000ULL; w=v; }
      if(w<1||w>1000000000ULL||w==old||contains(w)) { continue; }
      idxs[na]=idx; olds[na]=old; ws[na]=w; na++;
      remVal(old); A[idx]=w; addVal(w);
    }
    if(na==0) continue;
    int ns=occS+occP;
    int ok=0;
    if(ns<=cur) ok=1;
    else { int d=ns-cur; if(d<=60 && rnd()<exp(-(double)d/T)) ok=1; }
    if(ok){ cur=ns; if(ns<bestScore){ bestScore=ns; memcpy(bestA,A,sizeof(A)); save(out); fprintf(stderr,"[%.1fs] %d\n",el,ns); } }
    else { for(int t=na-1;t>=0;t--){ remVal(ws[t]); A[idxs[t]]=olds[t]; addVal(olds[t]); } }
  }
  fprintf(stderr,"done steps=%lld best=%d\n",steps,bestScore);
  return 0;
}
