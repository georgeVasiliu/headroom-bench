#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
static int a[N], b[3*N], C[N], dkbuf[N];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }

/* delta for flipping j, without storing */
static inline int delta_only(int j){
  int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); }
  return -4*acc;
}
/* delta for flipping j, storing dk */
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
static void save(const char *out){
  FILE *f=fopen(out,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-', f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  unsigned long seed = strtoul(argv[1],0,10); long ms = atol(argv[2]); const char*out=argv[3];
  long R = (argc>4)? atol(argv[4]) : 20000;
  const char*logf = (argc>5)? argv[5] : 0;
  rs = (uint64_t)seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL; if(!rs) rs=12345;
  for(int i=0;i<20;i++) rnd();
  double t0=now(), tlog=t0;
  int bestE = 1<<30; int besta[N];
  long rounds=0, iters=0;
  FILE *lf = logf? fopen(logf,"w") : 0;
  while(now()-t0 < ms/1000.0){
     if(rounds==0 || (rounds%5==0)) { for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
     else { memcpy(a,besta,sizeof a); int k=1+ri(7); for(int t=0;t<k;t++){ int p=ri(N); a[p]=-a[p]; } }
     sync_b(); compute();
     if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out); }
     int tabu[N]; memset(tabu,0,sizeof tabu);
     for(long it=1; it<=R; it++){
        int bd=1<<30, bj=-1;
        for(int j=0;j<N;j++){
           int d=delta_only(j); int ne=E+d;
           if(tabu[j]>it && ne>=bestE) continue;
           if(ne<bd || (ne==bd && (rnd()&1))){ bd=ne; bj=j; }
        }
        if(bj<0){ memset(tabu,0,sizeof tabu); continue; }
        int d=delta_store(bj); applyflip(bj,d); iters++;
        tabu[bj]=it + 5 + ri(11);
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a); save(out); }
     }
     rounds++;
     if(lf && now()-tlog>0.5){ tlog=now(); fprintf(lf,"%.2f %d %ld\n", now()-t0, bestE, iters); fflush(lf); }
  }
  printf("seed %lu bestE %d iters %ld rounds %ld\n", seed, bestE, iters, rounds);
  if(lf){ fprintf(lf,"%.2f %d %ld END\n", now()-t0, bestE, iters); fclose(lf);} 
  return 0;
}
