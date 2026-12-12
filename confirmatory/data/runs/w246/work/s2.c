#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N], C[N];
static long long E;
static uint64_t rs;
static int skew=0;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void initC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; } }
static inline void flip(int i){
  int ai=a[i];
  for(int k=1;k<N-i;k++) C[k]-=2*ai*a[i+k];
  for(int k=1;k<=i;k++) C[k]-=2*a[i-k]*ai;
  a[i]=-ai;
}
static inline int deltaof(int i){
  int ai=a[i], s=0, m = i<N-1-i?i:N-1-i;
  for(int k=1;k<N-i;k++) s+=C[k]*a[i+k];
  for(int k=1;k<=i;k++) s+=C[k]*a[i-k];
  int q=N-1-2*m;
  for(int k=1;k<=m;k++) if(a[i+k]==a[i-k]) q+=4;
  return 4*q-4*ai*s;
}
static inline int nmoves(void){ return skew?N/2:N; }
static inline int d_m(int i){ if(!skew) return deltaof(i); int j=N-1-i; int d1=deltaof(i); flip(i); int d2=deltaof(j); flip(i); return d1+d2; }
static inline void f_m(int i){ if(!skew) flip(i); else { flip(i); flip(N-1-i); } }

static int best[N]; static long long bestE=1LL<<62;
static double t0; static const char*out;
static long long iters=0;
static void savebest(void){
  FILE*f=fopen(out,"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"[%.1fs it=%lld] E=%lld F=%.4f\n", now()-t0, iters, bestE, (double)N*N/(2.0*bestE));
}
static inline void record(void){ if(E<bestE){ bestE=E; memcpy(best,a,sizeof(a)); savebest(); } }

static void randinit(void){
  if(!skew) for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  else { for(int i=0;i<N/2;i++) a[i]=(xr()&1)?1:-1;
    for(int i=1;i<=N/2;i++) a[N-i]=((i&1)?-1:1)*a[i-1]; }
  initC();
}
// SA annealing from T0 to Tmin, alpha per sweep
static void anneal(double T0,double Tmin,double alpha,double tlim){
  double T=T0; int M=nmoves();
  while(T>Tmin){
    for(int s=0;s<M;s++){ int i=(int)(xr()%(uint64_t)M); int d=d_m(i);
      if(d<=0||urand()<exp(-(double)d/T)){ f_m(i); E+=d; if(E<bestE) record(); } }
    iters+=M; T*=alpha;
    if(tlim>0 && now()-t0>tlim) return;
  }
}


static void polish(void){
  int improved=1;
  while(improved){ improved=0;
    int M=nmoves();
    for(int i=0;i<M;i++){ int d=d_m(i); if(d<0){ f_m(i); E+=d; improved=1; if(E<bestE) record(); } } }
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;   // 0 SA,1 SAW,2 TS,3 ILS ; +10 => skew
  uint64_t seed = argc>2?strtoull(argv[2],0,10):1;
  double p1 = argc>3?atof(argv[3]):30.0;
  double p2 = argc>4?atof(argv[4]):0.5;
  double alpha = argc>5?atof(argv[5]):0.995;
  double tlimit = argc>6?atof(argv[6]):10.0;
  out = argc>7?argv[7]:"/work/best.txt";
  if(mode>=10){ skew=1; mode-=10; }
  const char*seedfile = argc>8?argv[8]:0;
  t0=now(); rs=seed*2654435761u+12345u; if(!rs) rs=99; for(int i=0;i<64;i++) xr();
  long long runs=0;
  int sav[N]; long long savE;
  if(seedfile && mode!=3){ FILE*fp=fopen(seedfile,"r"); int cnt=0,ch; while((ch=fgetc(fp))!=EOF && cnt<N){ if(ch=='+')a[cnt++]=1; else if(ch=='-')a[cnt++]=-1; } fclose(fp); initC(); record(); for(int i=0;i<N;i++) best[i]=a[i]; bestE=E; savebest(); seedfile=0; }
  if(mode==3){ // ILS
    if(seedfile){ FILE*fp=fopen(seedfile,"r"); int cnt=0,ch; while((ch=fgetc(fp))!=EOF && cnt<N){ if(ch=='+')a[cnt++]=1; else if(ch=='-')a[cnt++]=-1; } fclose(fp); initC(); record(); }
    else randinit();
    record();
    anneal(p1,p2,alpha,0);
    memcpy(sav,a,sizeof(a)); savE=E;
    double curE=(double)E;
    while(now()-t0<tlimit){
      int k=1+(int)(xr()%3u);
      for(int t=0;t<k;t++){ int i=(int)(xr()%(uint64_t)nmoves()); int d=d_m(i); f_m(i); E+=d; }
      anneal(p1,p2,alpha,tlimit);
      polish();
      if((double)E<=curE){ curE=(double)E; memcpy(sav,a,sizeof(a)); savE=E; }
      else { memcpy(a,sav,sizeof(a)); E=savE; initC(); }
      runs++;
      if((runs%300)==0){ memcpy(a,best,sizeof(a)); initC(); for(int t=0;t<8;t++){ int i=(int)(xr()%(uint64_t)nmoves()); int d=d_m(i); f_m(i); E+=d; } anneal(p1,p2,alpha,0); polish(); memcpy(sav,a,sizeof(a)); savE=E; curE=(double)E; }
    }
  } else while(now()-t0<tlimit){
    if(seedfile){ FILE*fp=fopen(seedfile,"r"); int cnt=0,ch; while((ch=fgetc(fp))!=EOF && cnt<N){ if(ch=='+')a[cnt++]=1; else if(ch=='-')a[cnt++]=-1; } fclose(fp); initC(); seedfile=0; }
    else randinit();
    record(); runs++;
    if(mode==0){ anneal(p1,p2,alpha,tlimit); }
    else if(mode==1){
      long long stallmax=(long long)(p1*nmoves()); long long stall=0;
      while(1){ int i=(int)(xr()%(uint64_t)nmoves()); int d=d_m(i);
        if(d<=0){ f_m(i); E+=d; if(E<bestE){ record(); stall=0; } } else stall++;
        iters++;
        if(stall>stallmax) break;
        if((iters&511)==0 && now()-t0>tlimit) break; }
    } else {
      static int tab[N]; memset(tab,0,sizeof(tab));
      int tenure=(int)p1, stallmax=(int)p2; long long it=0,last=0;
      while(1){ int bi=-1,bd=INT_MAX; int M=nmoves();
        for(int i=0;i<M;i++){ int d=d_m(i); if(tab[i]<=it || E+d<bestE){ if(d<bd){bd=d;bi=i;} } }
        if(bi<0) break;
        f_m(bi); E+=bd; tab[bi]=it+tenure; it++; iters++;
        if(E<bestE){ record(); last=it; }
        if(it-last>stallmax) break;
        if((it&127)==0 && now()-t0>tlimit) break; }
    }
  }
  fprintf(stderr,"mode=%d skew=%d runs=%lld iters=%lld bestE=%lld F=%.4f time=%.1f\n",mode,skew,runs,iters,bestE,(double)N*N/(2.0*bestE),now()-t0);
  return 0;
}
