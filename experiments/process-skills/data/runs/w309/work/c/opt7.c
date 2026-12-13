#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
static int A[N*N]; static int xs[N]; static long long h[N];
static unsigned long long rs;
static inline unsigned long long rnd64(void){ unsigned long long z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static long long direct(void){ long long E=0; for(int d=1;d<=N;d++){long long s=0; for(int i=d;i<=N;i+=d){s+=xs[i-1];E+=s*s;}} return E;}
static inline long long delt(int i){ return -4*(long long)xs[i]*(h[i]-(long long)A[i*N+i]*xs[i]); }
static inline void flip(int i){ int xi=xs[i]; const int*Ai=A+i*N; for(int j=0;j<N;j++) h[j]-=2*(long long)xi*Ai[j]; xs[i]=-xi; }
static long long E; static long long bestE; static char bests[N]; static double t0;
static void saveBest(void){ FILE*f=fopen("/work/best.txt","w"); if(!f)return; for(int i=0;i<N;i++) fputc(bests[i]?'+':'-',f); fputc('\n',f); fclose(f); }
static void noteBest(void){ if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bests[k]=xs[k]>0; saveBest(); fprintf(stderr,"  best %lld t=%.1f\n",bestE,now()-t0); } }
static void setH(void){ for(int i=0;i<N;i++){ long long r=0; const int*Ai=A+i*N; for(int j=0;j<N;j++) r+=(long long)Ai[j]*xs[j]; h[i]=r; } }
static void loadBest(void){ for(int k=0;k<N;k++) xs[k]=bests[k]?1:-1; setH(); E=direct(); }
static void greedy1(void){ int imp=1; while(imp){ imp=0; for(int i=0;i<N;i++){ long long d=delt(i); if(d<0){ flip(i); E+=d; imp=1; } } } }
static long long dl[N];
static void pairPolish(void){
    while(1){ long long bd=0; int bi=-1,bj=-1;
        for(int i=0;i<N;i++) dl[i]=delt(i);
        for(int i=0;i<N;i++){ const int*Ai=A+i*N; long long xi=xs[i],di=dl[i];
            for(int j=i+1;j<N;j++){ long long d=di+dl[j]+8*(long long)Ai[j]*xi*xs[j]; if(d<bd){bd=d;bi=i;bj=j;} } }
        if(bi<0) break; flip(bi); flip(bj); E+=bd; }
}

#define MAXC 400
static int candI[MAXC],candJ[MAXC]; static long long candD[MAXC];
static void triplePolish(int passes){
  for(int p=0;p<passes;p++){
    int nc=0;
    for(int i=0;i<N;i++) dl[i]=delt(i);
    // find top MAXC best pair deltas (most negative)
    for(int i=0;i<N;i++){ const int*Ai=A+i*N; long long xi=xs[i],di=dl[i];
      for(int j=i+1;j<N;j++){ long long d=di+dl[j]+8*(long long)Ai[j]*xi*xs[j];
        if(nc<MAXC){ candI[nc]=i;candJ[nc]=j;candD[nc]=d;nc++; }
        else { int worst=0; for(int t=1;t<MAXC;t++) if(candD[t]>candD[worst]) worst=t;
               if(d<candD[worst]){candI[worst]=i;candJ[worst]=j;candD[worst]=d;} } } }
    long long bd=0; int bi=-1,bj=-1,bk=-1;
    for(int c=0;c<nc;c++){ int i=candI[c],j=candJ[c]; long long base=candD[c];
      long long xi=xs[i],xj=xs[j];
      for(int k=0;k<N;k++){ if(k==i||k==j) continue;
        long long d=base+dl[k]+8*(long long)A[i*N+k]*xi*xs[k]+8*(long long)A[j*N+k]*xj*xs[k];
        if(d<bd){bd=d;bi=i;bj=j;bk=k;} } }
    if(bi<0) break;
    flip(bi); flip(bj); flip(bk); E+=bd;
    greedy1(); pairPolish();
  }
}

static void lahc(long long *hist,int L,double slice){
    for(int i=0;i<L;i++) hist[i]=E;
    int v=0; long long iters=0; double bstart=now();
    while(1){ if((iters&0x1FF)==0 && now()-bstart>slice) break; iters++;
        int i=rndint(N); long long d=delt(i); long long nE=E+d;
        if(nE<=hist[v]||nE<=E){ flip(i); E=nE; }
        hist[v]=E; v++; if(v==L)v=0; }
}
int main(int argc,char**argv){
    double timelimit=argc>1?atof(argv[1]):20.0;
    rs=argc>2?strtoull(argv[2],0,10):1ULL;
    const char* initf=argc>3?argv[3]:"";
    int L=argc>4?atoi(argv[4]):1000;
    int maxpert=argc>5?atoi(argv[5]):25;
    int D=argc>6?atoi(argv[6]):25;
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){int q=N/d; for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){int mx=i>j?i:j; A[(i-1)*N+(j-1)]+=q-mx/d+1;}}
    if(initf[0]){ FILE*f=fopen(initf,"r"); int k=0,c; while((c=fgetc(f))!=EOF&&k<N){ if(c=='+')xs[k++]=1; else if(c=='-')xs[k++]=-1;} fclose(f); if(k!=N){fprintf(stderr,"bad init\n");return 1;} }
    else for(int i=0;i<N;i++) xs[i]=(rnd64()&1)?1:-1;
    E=direct(); setH(); bestE=E; for(int i=0;i<N;i++) bests[i]=xs[i]>0; saveBest();
    t0=now();
    long long *hist=malloc(sizeof(long long)*L);
    greedy1(); pairPolish(); greedy1(); if(E<bestE) noteBest();
    long long curE=bestE; int fails=0;
    while(now()-t0<timelimit){
        int k=1+rndint(maxpert);
        for(int t=0;t<k;t++){ int i=rndint(N); long long d=delt(i); flip(i); E+=d; }
        lahc(hist,L,0.30);
        greedy1(); pairPolish(); triplePolish(2); greedy1(); pairPolish();
        if(E<bestE) noteBest();
        if(E<=bestE+D){ curE=E; fails=0; }
        else { fails++; loadBest(); }
        if(fails>3){ fails=0; loadBest(); }
    }
    loadBest(); fprintf(stderr,"final best=%lld\n",bestE); printf("%lld\n",bestE); return 0;
}
