#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], Kd[N+1], W[N*N], diag[N+1];
static long long H[N+1], E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline long long delta(int i){ return -4LL*x[i]*(H[i]-(long long)diag[i]*x[i]); }
static inline void flip(int i){
  int j, *row=&W[(i-1)*N]; int old=x[i]; x[i]=-old; long long dH=-2LL*old;
  for(j=0;j<N;j++) H[j+1]+=dH*row[j];
}
static void initW(void){ int d,l,lp,i;
  for(d=1;d<=N;d++) Kd[d]=N/d;
  memset(W,0,sizeof(W));
  for(d=1;d<=N;d++){int K=Kd[d];
    for(l=1;l<=K;l++) for(lp=1;lp<=K;lp++){int mx=l>lp?l:lp; W[(l*d-1)*N+(lp*d-1)]+=K-mx+1;}}
  for(i=1;i<=N;i++) diag[i]=W[(i-1)*N+(i-1)]; }
static void initH(void){ int i,j; for(i=1;i<=N;i++){long long s=0; int*row=&W[(i-1)*N]; for(j=1;j<=N;j++) s+=(long long)row[j-1]*x[j]; H[i]=s;} }
static long long computeE(void){ long long s=0; int d,i,t; for(d=1;d<=N;d++){t=0;for(i=d;i<=N;i+=d){t+=x[i];s+=(long long)t*t;}} return s; }
static void randinit(void){ int i; for(i=1;i<=N;i++) x[i]=(xr()&1)?1:-1; initH(); E=computeE(); }
static void save(const char*p,long long e){ char t[512]; snprintf(t,sizeof(t),"%s.tmp",p); FILE*f=fopen(t,"w"); int i; for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename(t,p); }
static int lg[200000],nlog;
static void descend(void){ for(;;){ long long best=0; int bi=-1,i; for(i=1;i<=N;i++){long long d=delta(i); if(d<best){best=d;bi=i;}} if(bi<0)break; E+=best; flip(bi); lg[nlog++]=bi; } }
static void undoAll(void){ int q; for(q=nlog-1;q>=0;q--){int p=lg[q]; E+=delta(p); flip(p);} nlog=0; }
/* best-improvement 2-flip pass; returns 1 if improved */
static int twoflip(void){
  long long best=0; int bi=-1,bj=-1,i,j;
  long long d1[N+1];
  for(i=1;i<=N;i++) d1[i]=delta(i);
  for(i=1;i<=N;i++){ int*row=&W[(i-1)*N]; long long xi=x[i],di=d1[i];
    for(j=i+1;j<=N;j++){ long long d=di+d1[j]+8LL*row[j-1]*xi*x[j]; if(d<best){best=d;bi=i;bj=j;} } }
  if(bi<0) return 0;
  E+=delta(bi); flip(bi); lg[nlog++]=bi; E+=delta(bj); flip(bj); lg[nlog++]=bj; return 1;
}

static int xb[N+1]; static long long Hb[N+1], Eb;
static void store(void){ memcpy(xb,x,sizeof(x)); memcpy(Hb,H,sizeof(H)); Eb=E; }
static void restore(void){ memcpy(x,xb,sizeof(x)); memcpy(H,Hb,sizeof(H)); E=Eb; }
int main(int argc,char**argv){
  int mode=atoi(argv[1]); rs=strtoull(argv[2],0,10)|1; double tlimit=atof(argv[3]); const char*out=argv[4];
  double p1=atof(argv[5]); int ip1=atoi(argv[6]); int ip2=atoi(argv[7]);
  initW(); clock_t c0=clock();
  long long bestE=1LL<<60; int restarts=0;
  if(mode==0){ /* ILS + 2flip descent */
    while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
      randinit(); nlog=0; descend(); while(twoflip()); descend(); restarts++;
      long long curE=E; if(curE<bestE){bestE=curE; save(out,bestE); printf("R%d best %lld t=%.1f\n",restarts,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout);}
      int sinceimp=0;
      while(sinceimp<ip1 && (double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
        nlog=0; int k=ip2+(int)(urand()*(ip2/2+1)),q; for(q=0;q<k;q++){int p=1+(int)(urand()*N); E+=delta(p); flip(p); lg[nlog++]=p;}
        descend(); while(twoflip()); descend(); sinceimp++;
        if(E<bestE){bestE=E; save(out,bestE); printf("best %lld t=%.1f\n",bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout); sinceimp=0; curE=E;}
        else if(E<curE || urand()<exp(-(double)(E-curE)/p1)) curE=E;
        else undoAll();
      }
    }
  } else if(mode==2){ /* ILS warm start + best-restore */
    int i;
    if(argc>9){ FILE*f=fopen(argv[9],"r"); int c,idx=1; while((c=fgetc(f))!=EOF && idx<=N){ if(c=='+'){x[idx++]=1;} else if(c=='-'){x[idx++]=-1;} } fclose(f); initH(); E=computeE(); }
    else randinit();
    nlog=0; descend(); while(twoflip()); descend(); store(); bestE=E; save(out,bestE);
    printf("init %lld\n",bestE); fflush(stdout);
    int sinceimp=0;
    while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
      nlog=0;
      if(sinceimp>=ip1){ restore(); int q,k=8+(int)(urand()*20); for(q=0;q<k;q++){int p=1+(int)(urand()*N); E+=delta(p); flip(p); lg[nlog++]=p;} sinceimp=0; }
      else { int q,k=ip2+(int)(urand()*(ip2/2+1)); for(q=0;q<k;q++){int p=1+(int)(urand()*N); E+=delta(p); flip(p); lg[nlog++]=p;} }
      descend(); while(twoflip()); descend(); sinceimp++;
      if(E<bestE){bestE=E; store(); save(out,bestE); printf("best %lld t=%.1f\n",bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout); sinceimp=0; }
      else if(E<Eb || urand()<exp(-(double)(E-Eb)/p1)) { }
      else undoAll();
    }
  } else { /* tabu search */
    int tabu[N+1], iter=0; int tenure=ip1;
    while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
      randinit(); restarts++; memset(tabu,0,sizeof(tabu)); iter=0; long long curbest=E;
      if(E<bestE){bestE=E; save(out,bestE);}
      int noimp=0;
      while(noimp<ip2 && (double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
        long long best=1LL<<62; int bi=-1,i;
        for(i=1;i<=N;i++){ long long d=delta(i); if(tabu[i]>iter && !(E+d<bestE)) continue; if(d<best){best=d;bi=i;} }
        if(bi<0){ noimp=ip2; break; }
        E+=best; flip(bi); iter++; tabu[bi]=iter+tenure+(int)(urand()*tenure);
        if(E<bestE){bestE=E; save(out,bestE); printf("R%d best %lld t=%.1f\n",restarts,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC); fflush(stdout); noimp=0; curbest=E;}
        else noimp++;
      }
    }
  }
  printf("DONE best %lld\n",bestE);
  return 0;
}
