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
static long long dvec1(int i,int*d){ int ai=a[i]; long long dE=0;
 for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
  int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static long long dvec2(int p,int q,int*d){ int ap=a[p], aq=a[q]; int kk=q-p; long long dE=0;
 for(int k=1;k<N;k++){ int s1=0; if(p+k<N) s1+=a[p+k]; if(p-k>=0) s1+=a[p-k];
  int s2=0; if(q+k<N) s2+=a[q+k]; if(q-k>=0) s2+=a[q-k];
  int dd=-2*ap*s1-2*aq*s2; if(k==kk) dd+=4*ap*aq;
  d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; } return dE; }
static int fv;
static inline long long dfree(int j,int*d){ if(fv==N) return dvec1(j,d); int m=N-1-j; return dvec2(j<m?j:m, j<m?m:j, d); }
static inline void applyfree(int j,int*d){ for(int k=1;k<N;k++) C[k]+=d[k];
  if(fv==N) a[j]=-a[j]; else { int m=N-1-j; a[j]=-a[j]; a[m]=-a[m]; } }
static void perturb(int p){ for(int q=0;q<p;q++){ int j=rnd(fv); if(fv==N) a[j]=-a[j]; else { a[j]=-a[j]; a[N-1-j]=-a[N-1-j]; } } compute(); }
static int tabu[N]; static int dbest[N], dcur[N];
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); st=atoll(argv[2])*2654435761ULL+12345; if(!st) st=88172645463325252ULL;
  fv=atoi(argv[3]); const char*outp=argv[4];
  int tbase=atoi(argv[5]), trange=atoi(argv[6]); long long stag=atoll(argv[7]);
  bestE=1LL<<60;
  if(argc>8){ FILE*f=fopen(argv[8],"r"); if(f){ char buf[100000]; size_t n=fread(buf,1,99999,f); fclose(f); int q=0;
     for(size_t i=0;i<n&&q<N;i++){ if(buf[i]=='+')a[q++]=1; else if(buf[i]=='-')a[q++]=-1; }
     if(q!=N) { fprintf(stderr,"bad init file\n"); return 1;} } }
  else for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  if(fv!=N) for(int j=0;j<fv;j++) a[N-1-j]=(j&1)?-a[j]:a[j];
  compute(); memcpy(best,a,sizeof(a)); bestE=E; savebest(outp);
  double t0=now(), lastrep=0; long long it=0, lastimp=0;
  for(int j=0;j<N;j++) tabu[j]=0;
  while(now()-t0<tlimit){
    it++;
    long long bd=0; int bi=-1;
    for(int j=0;j<fv;j++){
      long long dd=dfree(j,dcur);
      if(tabu[j]>it && !(E+dd<bestE)) continue;
      if(bi<0 || dd<bd){ bd=dd; bi=j; memcpy(dbest,dcur,sizeof(dcur)); }
    }
    if(bi<0){ for(int j=0;j<fv;j++){ long long dd=dfree(j,dcur); if(bi<0||dd<bd){bd=dd;bi=j;memcpy(dbest,dcur,sizeof(dcur));} } }
    applyfree(bi,dbest); E+=bd;
    tabu[bi]=it+tbase+rnd(trange);
    if(E<bestE){ bestE=E; memcpy(best,a,sizeof(a)); savebest(outp); lastimp=it; }
    if(it-lastimp>stag){ memcpy(a,best,sizeof(a)); compute(); perturb(1+rnd(4)); lastimp=it; for(int j=0;j<N;j++) tabu[j]=0; }
    if(now()-t0>lastrep+10){ lastrep=now()-t0;
      fprintf(stderr,"t=%.0f it=%lld bestE=%lld merit=%.4f\n",lastrep,it,bestE,(double)N*N/(2.0*(double)bestE)); }
  }
  fprintf(stderr,"FINAL it=%lld bestE=%lld merit=%.4f\n",it,bestE,(double)N*N/(2.0*(double)bestE));
  return 0; }
