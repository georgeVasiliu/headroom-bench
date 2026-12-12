#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int x[N+1];
static int Md[N+1];
static int offs[N+1];
static int *S;
static long long E;
static int *plist[N+1];
static int pcnt[N+1];
static int bestx[N+1];
static long long bestE;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;}
static inline double rndd(void){ return (rnd()>>11) * (1.0/9007199254740992.0); }

static long long computeE(void){
  long long e=0;
  for(int d=1;d<=N;d++){
    int t=0;
    for(int i=d;i<=N;i+=d){ t+=x[i]; e += (long long)t*t; }
  }
  return e;
}

static void buildS(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Md[d]=N/d; offs[d]=tot; tot+=Md[d]; }
  S=malloc(sizeof(int)*tot);
  int t=0;
  for(int d=1;d<=N;d++){ t=0; for(int m=1;m<=Md[d];m++){ t+=x[m*d]; S[offs[d]+m-1]=t; } }
  E=0; for(int k=0;k<tot;k++) E += (long long)S[k]*S[k];
  int *cnt=calloc(N+1,sizeof(int));
  for(int i=1;i<=N;i++) for(int d=1;d<=N;d++) if(i%d==0) cnt[i] += Md[d]-i/d+1;
  for(int i=1;i<=N;i++){ pcnt[i]=cnt[i]; plist[i]=malloc(sizeof(int)*cnt[i]); int k=0;
    for(int d=1;d<=N;d++) if(i%d==0) for(int m=i/d;m<=Md[d];m++) plist[i][k++]=offs[d]+m-1;
    if(k!=cnt[i]){fprintf(stderr,"mismatch\n");exit(1);} }
  free(cnt);
}

static inline long long flip(int i){
  int delta=-2*x[i];
  long long dE=0;
  int *pl=plist[i]; int c=pcnt[i];
  for(int k=0;k<c;k++){ int p=pl[k]; int s=S[p]; dE += 2*(long long)delta*s + (long long)delta*delta; S[p]=s+delta; }
  x[i]=-x[i]; E+=dE; return dE;
}

static void save(void){
  FILE*f=fopen("/work/best_seq.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"new best E=%lld\n",bestE);
}

int main(int argc,char**argv){
  rngstate = argc>1?strtoull(argv[1],0,10):88172645463325252ULL;
  double tlim = argc>2?atof(argv[2]):10.0;
  double T0 = argc>3?atof(argv[3]):400.0;
  double T1 = argc>4?atof(argv[4]):0.5;
  int seedbest = argc>5?atoi(argv[5]):0;
  clock_t start=clock();
  bestE = 1LL<<62;
  // init
  for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
  buildS();
  long long iter=0;
  double total_iters = 2.0e9; // replaced by time-based schedule
  (void)total_iters;
  // We'll do restarts: each restart has a fixed number of sweeps
  int sweeps_per_run = 3000;
  while(1){
    // random restart (keep best if improving pattern: half restarts from best)
    if(bestE < (1LL<<60) && (rnd()&1)) { for(int i=1;i<=N;i++) x[i]=bestx[i]; }
    else { for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
    buildS();
    long long runbest=E; int runbestx[N+1]; for(int i=1;i<=N;i++) runbestx[i]=x[i];
    for(int sw=0; sw<sweeps_per_run; sw++){
      double frac = (double)sw/(double)sweeps_per_run;
      double T = T0 * pow(T1/T0, frac);
      for(int k=0;k<N;k++){
        int i = 1 + (int)(rnd()%N);
        long long dE = flip(i);
        if(dE>0){
          if(rndd() >= exp(-(double)dE/T)) flip(i); // revert
        }
        iter++;
      }
      if(E<runbest){ runbest=E; for(int i=1;i<=N;i++) runbestx[i]=x[i]; }
      if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; save(); }
      if(((clock()-start)/(double)CLOCKS_PER_SEC) > tlim) { goto done; }
    }
    // polish runbest with steepest descent
    for(int i=1;i<=N;i++) x[i]=runbestx[i];
    buildS();
    int improved=1;
    while(improved){
      improved=0;
      for(int i=1;i<=N;i++){
        long long dE = flip(i);
        if(dE<0){ improved=1; if(E<bestE){ bestE=E; for(int k=1;k<=N;k++) bestx[k]=x[k]; save(); } }
        else flip(i);
      }
    }
    if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; save(); }
    if(((clock()-start)/(double)CLOCKS_PER_SEC) > tlim) break;
  }
done:
  for(int i=1;i<=N;i++) x[i]=bestx[i];
  fprintf(stderr,"FINAL best E=%lld  iters=%lld\n",bestE,iter);
  save();
  return 0;
}
