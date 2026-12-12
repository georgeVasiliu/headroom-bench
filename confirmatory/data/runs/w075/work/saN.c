#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 178
#endif
#ifndef DMAX
#define DMAX 600
#endif
static int a[N], b[3*N], C[N], dkbuf[N];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static inline double rand01(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){
  int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); }
  return -4*acc;
}
static inline int delta_store(int j){
  int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); }
  return -4*acc;
}
static inline void applyflip(int j,int d){
  a[j]=-a[j]; b[N+j]=a[j];
  for(int k=1;k<N;k++) C[k]+=dkbuf[k];
  E+=d;
}
static void save(const char *out,int *s){
  FILE *f=fopen(out,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(s[i]>0?'+':'-', f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  /* args: seed ms out mode beta0 beta1 L logf */
  unsigned long seed = strtoul(argv[1],0,10); long ms=atol(argv[2]); const char*out=argv[3];
  int mode = atoi(argv[4]);
  double beta0=atof(argv[5]), beta1=atof(argv[6]);
  long L = atol(argv[7]);
  const char*logf = (argc>8)? argv[8] : 0;
  rs = (uint64_t)seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL; if(!rs) rs=12345;
  for(int i=0;i<20;i++) rnd();
  double t0=now(), tlog=t0;
  int bestE=1<<30, besta[N];
  long cycles=0, flips=0;
  FILE *lf = logf? fopen(logf,"w"):0;
  int tab[2*DMAX+1];
  while(now()-t0 < ms/1000.0){
    if(cycles==0 || (cycles%7)==0){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
    else { memcpy(a,besta,sizeof a); int k=1+ri(6); for(int t=0;t<k;t++){ int p=ri(N); a[p]=-a[p]; } }
    sync_b(); compute();
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
    for(long t=0;t<L;t++){
      if((t&4095)==0){
        double frac=(double)t/(double)L;
        double beta=beta0+(beta1-beta0)*frac;
        for(int d=-DMAX;d<=DMAX;d++){ double v = (d<=0)? 1.0 : exp(-beta*(double)d); tab[d+DMAX]=(int)(v*1e9); }
      }
      int j=ri(N);
      int d=delta_store(j);
      int acc;
      if(mode==0){ acc = (d<=0) || (d<=DMAX && (long)(rnd()%1000000000UL) < (long)tab[d+DMAX]); }
      else { double frac=(double)t/(double)L; int thr=(int)((1.0-frac)*beta0*10.0); acc = (d<=thr); }
      if(acc){ applyflip(j,d); flips++; if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta);} }
    }
    /* greedy quench */
    for(;;){
      int bd=0,bj=-1;
      for(int j=0;j<N;j++){ int d=delta_only(j); if(d<bd){ bd=d; bj=j; } }
      if(bj<0) break;
      int d=delta_store(bj); applyflip(bj,d);
    }
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
    cycles++;
    if(lf && now()-tlog>0.5){ tlog=now(); fprintf(lf,"%.2f %d %ld %ld\n", now()-t0, bestE, flips, cycles); fflush(lf);} 
  }
  printf("seed %lu mode %d b0 %.3f b1 %.3f L %ld bestE %d flips %ld cycles %ld\n",seed,mode,beta0,beta1,L,bestE,flips,cycles);
  if(lf){ fprintf(lf,"%.2f %d %ld %ld END\n", now()-t0, bestE, flips, cycles); fclose(lf);} 
  return 0;
}
