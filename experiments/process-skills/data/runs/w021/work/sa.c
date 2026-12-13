#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int Q[N][N];
static int x[N], g[N];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static long long energy(){ long long e=0; for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)Q[i][j]*x[j]; e+=s*x[i]; } return e; }
static void setg(){ for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)Q[i][j]*x[j]; g[i]=(int)s; } }

static long long bestE;
static int bestx[N];

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  const char* out = argc>1?argv[1]:"best.txt";
  double secs = argc>2?atof(argv[2]):30.0;
  int mode = argc>3?atoi(argv[3]):0;   // 0 = thue-morse start, 1 = random, 2 = multiplicative random
  rs = argc>4?strtoull(argv[4],0,10):88172645463325252ULL;
  if(!rs) rs=1;
  // build Q
  for(int d=1; d<=N; d++){
    int M=N/d;
    for(int a=1;a<=M;a++){
      int *Qr=&Q[a*d-1][0];
      for(int b=1;b<=M;b++){
        int mx = a>b?a:b;
        Qr[b*d-1] += (M-mx+1);
      }
    }
  }
  bestE = 1LL<<62;
  // init
  for(int i=0;i<N;i++){
    if(mode==0) x[i] = (__builtin_popcount(i)&1)?-1:1;
    else if(mode==1) x[i] = (rnd()&1)?1:-1;
    else x[i] = (rnd()&1)?1:-1;
  }
  setg(); E=energy();
  bestE=E; memcpy(bestx,x,sizeof(x)); savebest(out);
  printf("init E=%lld\n",E); fflush(stdout);
  int *tabu = calloc(N,sizeof(int));
  int *dl = malloc(N*sizeof(int));
  long long iter=0, stag=0;
  long long lastbest=E;
  clock_t t0=clock();
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > secs) break;
    // compute deltas
    int bestk=-1; int bestd=0;
    for(int k=0;k<N;k++){
      int d = -4*x[k]*g[k] + 4*Q[k][k];
      dl[k]=d;
      if(tabu[k]<=iter || E+d<bestE){
        if(bestk<0 || d<bestd || (d==bestd && (rnd()&1))){ bestk=k; bestd=d; }
      }
    }
    if(bestk<0){ // all tabu: pick random
      bestk = rnd()%N; bestd = dl[bestk];
    }
    // apply
    int xk=x[bestk];
    for(int j=0;j<N;j++) g[j] += -2*xk*Q[bestk][j];
    x[bestk]=-xk;
    E += bestd;
    iter++;
    tabu[bestk] = (int)(iter + 8 + rnd()%12);
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(out); printf("iter %lld E=%lld\n",iter,E); fflush(stdout); stag=0; }
    else { stag++; }
    if(stag > 20000 + 50*N){
      // restart: perturb best or fresh random
      if(rnd()&1){
        memcpy(x,bestx,sizeof(x));
        int nf = 5 + rnd()%20;
        for(int t=0;t<nf;t++) x[rnd()%N] = -(rnd()&1?1:1);
        // random flips
        for(int t=0;t<nf;t++){ int k=rnd()%N; x[k]=-x[k]; }
      } else {
        for(int i=0;i<N;i++) x[i] = (rnd()&1)?1:-1;
      }
      setg(); E=energy();
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(out); printf("restart E=%lld\n",E); fflush(stdout);}
      memset(tabu,0,N*sizeof(int));
      // tabu entries must be <= iter
      stag=0;
    }
  }
  printf("done bestE=%lld iter=%lld\n",bestE,iter);
  // write best
  for(int i=0;i<N;i++) x[i]=bestx[i];
  savebest(out);
  return 0;
}
