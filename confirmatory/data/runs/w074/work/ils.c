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
static int curx[N+1];
static long long curE;
static int savex[N+1];
static long long saveE;
static int *Ssave;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;}
static inline double rndd(void){ return (rnd()>>11) * (1.0/9007199254740992.0); }

static void buildS(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Md[d]=N/d; offs[d]=tot; tot+=Md[d]; }
  S=malloc(sizeof(int)*tot);
  Ssave=malloc(sizeof(int)*tot);
  int t=0;
  for(int d=1;d<=N;d++){ t=0; for(int m=1;m<=Md[d];m++){ t+=x[m*d]; S[offs[d]+m-1]=t; } }
  E=0; for(int k=0;k<tot;k++) E += (long long)S[k]*S[k];
  for(int i=1;i<=N;i++){
    int c=0;
    for(int d=1;d<=N;d++) if(i%d==0) c += Md[d]-i/d+1;
    pcnt[i]=c; plist[i]=malloc(sizeof(int)*c); int k=0;
    for(int d=1;d<=N;d++) if(i%d==0) for(int m=i/d;m<=Md[d];m++) plist[i][k++]=offs[d]+m-1;
  }
}

static inline long long flip(int i){
  int delta=-2*x[i];
  long long dE=0;
  int *pl=plist[i]; int c=pcnt[i];
  for(int k=0;k<c;k++){ int p=pl[k]; int s=S[p]; dE += 2*(long long)delta*s + (long long)delta*delta; S[p]=s+delta; }
  x[i]=-x[i]; E+=dE; return dE;
}

static void save_best(void){
  FILE*f=fopen("/work/ils_best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void descend(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++){
      long long dE = flip(i);
      if(dE<0) improved=1; else flip(i);
    }
  }
}

int main(int argc,char**argv){
  rngstate = argc>1?strtoull(argv[1],0,10):88172645463325252ULL;
  double tlim = argc>2?atof(argv[2]):10.0;
  int kmin = argc>3?atoi(argv[3]):2;
  int kmax = argc>4?atoi(argv[4]):8;
  int slackmul = argc>5?atoi(argv[5]):0;
  clock_t start=clock();
  bestE = 1LL<<62;
  for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
  x[1]=1;
  buildS();
  long long iters=0;
  int k=kmin;
  while(1){
    descend();
    iters++;
    curE=E; for(int i=1;i<=N;i++) curx[i]=x[i];
    if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; save_best(); fprintf(stderr,"best %lld it %lld\n",bestE,iters);}
    // kick
    int kk = kmin + (int)(rnd()%(unsigned)(kmax-kmin+1));
    for(int t=0;t<kk;t++){ int i=1+(int)(rnd()%N); flip(i); }
    descend();
    if(E < curE || (slackmul>0 && E <= curE + (long long)(rnd()%slackmul))) {
      // accept
    } else {
      for(int i=1;i<=N;i++) x[i]=curx[i];
      buildS(); // recompute (cheap-ish) - or restore S
    }
    if(((clock()-start)/(double)CLOCKS_PER_SEC) > tlim){
      // final polish
      for(int i=1;i<=N;i++) x[i]=bestx[i];
      buildS(); descend();
      if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; }
      break;
    }
  }
  save_best();
  fprintf(stderr,"FINAL best E=%lld iters=%lld\n",bestE,iters);
  return 0;
}
