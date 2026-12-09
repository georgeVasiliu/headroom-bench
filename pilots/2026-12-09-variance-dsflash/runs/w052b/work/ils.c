#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N], C[N];
static long long E;
static unsigned long long st;
static inline unsigned long long xr(){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline double ur(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int n){ return (int)(ur()*n); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static long long bestE; static int best[N];
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static void savebest(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void setbest(const char*p){ if(E<bestE){bestE=E; memcpy(best,a,sizeof(a)); savebest(p);} }
// delta for flipping single index i (no apply)
static long long dvec1(int i,int*d){ int ai=a[i]; long long dE=0;
 for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
  int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
// delta for flipping two indices p<q
static long long dvec2(int p,int q,int*d){ int ap=a[p], aq=a[q]; int kk=q-p; long long dE=0;
 for(int k=1;k<N;k++){ int s1=0; if(p+k<N) s1+=a[p+k]; if(p-k>=0) s1+=a[p-k];
  int s2=0; if(q+k<N) s2+=a[q+k]; if(q-k>=0) s2+=a[q-k];
  int dd=-2*ap*s1-2*aq*s2; if(k==kk) dd+=4*ap*aq;
  d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static int fv;
// flip free variable j (skew: pair j, N-1-j) with best single move; returns delta
static long long dfree(int j,int*d){
  if(fv==N) return dvec1(j,d);
  int m=N-1-j; if(j<m) return dvec2(j,m,d); else return dvec2(m,j,d);
}
static inline void applyfree(int j,int*d){
  for(int k=1;k<N;k++) C[k]+=d[k];
  if(fv==N) a[j]=-a[j];
  else { int m=N-1-j; a[j]=-a[j]; a[m]=-a[m]; }
}
static void randomstart(){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  if(fv!=N) for(int j=0;j<fv;j++) a[N-1-j]=(j&1)?-a[j]:a[j];
  compute(); }
static void perturb(int p){ for(int q=0;q<p;q++){ int j=rnd(fv); if(fv==N) a[j]=-a[j]; else { a[j]=-a[j]; a[N-1-j]=-a[N-1-j]; } } compute(); }
static int d[N];
static long long descend(int firstimp){
  for(;;){
    long long bd=0; int bi=-1, ties=0;
    for(int j=0;j<fv;j++){ long long dd=dfree(j,d); if(dd<bd){bd=dd;bi=j;ties=1;} else if(dd==bd&&bi>=0&&dd<0){ ties++; if(rnd(ties)==0) bi=j; } }
    if(bi<0) return E;
    long long dd=dfree(bi,d); applyfree(bi,d); E+=dd;
  }
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); st=atoll(argv[2])*2654435761ULL+12345; if(!st) st=88172645463325252ULL;
  fv=atoi(argv[3]); const char*outp=argv[4]; int maxp=atoi(argv[5]);
  bestE=1LL<<60; double t0=now(),lastrep=0; long long iters=0, desc=0;
  int cur[N]; long long curE;
  randomstart(); descend(0); setbest(outp); memcpy(cur,a,sizeof(a)); curE=E;
  while(now()-t0<tlimit){
    iters++;
    memcpy(a,cur,sizeof(a)); compute();
    int p=1+rnd(maxp);
    perturb(p);
    descend(0); desc++;
    setbest(outp);
    if(E<=curE){ memcpy(cur,a,sizeof(a)); curE=E; }
    else { if(ur()<0.02){ randomstart(); descend(0); setbest(outp); memcpy(cur,a,sizeof(a)); curE=E; } }
    if(now()-t0>lastrep+10){ lastrep=now()-t0;
      fprintf(stderr,"t=%.0f it=%lld desc=%lld bestE=%lld merit=%.4f curE=%lld\n",lastrep,iters,desc,bestE,(double)N*N/(2.0*(double)bestE),curE); }
  }
  fprintf(stderr,"FINAL it=%lld bestE=%lld merit=%.4f\n",iters,bestE,(double)N*N/(2.0*(double)bestE));
  return 0; }
