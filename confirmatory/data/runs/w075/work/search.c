#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
static int a[N], C[N], dkbuf[N];
static long E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void compute(void){ long e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long)c*c;} E=e; }
static inline int hi_of(int j){ int t=N-1-j; return j>t?j:t; }

static inline long delta_of(int j){ int aj=a[j]; long d=0; int hi=hi_of(j);
  for(int k=1;k<=hi;k++){ int s=0; if(j+k<N)s+=a[j+k]; if(j-k>=0)s+=a[j-k]; int dk=-2*aj*s; dkbuf[k]=dk; d += 2L*C[k]*dk + (long)dk*dk; }
  return d; }

static inline void applyflip(int j,long d){ a[j]=-a[j]; int hi=hi_of(j); for(int k=1;k<=hi;k++) C[k]+=dkbuf[j? 0:0], C[k]=C[k]; for(int k=1;k<=hi;k++) C[k]+=dkbuf[k]; E+=d; }

static void save(const char *out, int *besta){
  FILE *f=fopen(out,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-', f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  unsigned long seed = strtoul(argv[1],0,10); long ms = atol(argv[2]); const char*out=argv[3];
  long R = (argc>4)? atol(argv[4]) : 20000;
  rs = (uint64_t)seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL; if(!rs) rs=12345;
  for(int i=0;i<20;i++) rnd();
  double t0=now();
  long bestE = 1L<<60; int besta[N];
  long rounds=0, iters=0;
  while(now()-t0 < ms/1000.0){
     if(rounds==0 || (rounds%5==0)) { for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
     else { memcpy(a,besta,sizeof a); int k=1+ri(7); for(int t=0;t<k;t++){ int p=ri(N); a[p]=-a[p]; } }
     compute();
     if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
     int tabu[N]; memset(tabu,0,sizeof tabu);
     for(long it=1; it<=R; it++){
        long bd=1L<<60; int bj=-1;
        for(int j=0;j<N;j++){
           long d=delta_of(j); long ne=E+d;
           if(tabu[j]>it && ne>=bestE) continue;
           if(ne<bd || (ne==bd && (rnd()&1))){ bd=ne; bj=j; }
        }
        if(bj<0){ memset(tabu,0,sizeof tabu); continue; }
        long d=delta_of(bj); applyflip(bj,d); iters++;
        tabu[bj]=it + 5 + ri(11);
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out,besta); }
     }
     rounds++;
  }
  printf("seed %lu bestE %ld iters %ld rounds %ld\n", seed, bestE, iters, rounds);
  return 0;
}
