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
static int divs[N+1][32];
static int ndivs[N+1];
static int bestx[N+1];
static long long bestE;
static int *Ssnap;
static double *exptab;   /* exptab[k] = exp(-k/256) for k<8192 */
#define EXPTABSZ 8192

static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;}
static inline double rndd(void){ return (rnd()>>11) * (1.0/9007199254740992.0); }

static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Md[d]=N/d; offs[d]=tot; tot+=Md[d]; }
  S=malloc(sizeof(int)*tot);
  Ssnap=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++){
    ndivs[i]=0;
    for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndivs[i]++]=d;
  }
  exptab=malloc(sizeof(double)*EXPTABSZ);
  for(int k=0;k<EXPTABSZ;k++) exptab[k]=exp(-(double)k/256.0);
}

static void buildS(void){
  int t;
  for(int d=1;d<=N;d++){ t=0; for(int m=1;m<=Md[d];m++){ t+=x[m*d]; S[offs[d]+m-1]=t; } }
  E=0; int tot=offs[N]+Md[N];
  for(int k=0;k<tot;k++) E += (long long)S[k]*S[k];
}

static inline int deltaE(int i){
  int delta=-2*x[i];
  int dE=0;
  int nd=ndivs[i];
  for(int q=0;q<nd;q++){
    int d=divs[i][q];
    int base=offs[d]+i/d-1;
    int cnt=Md[d]-i/d+1;
    const int *p=S+base;
    int acc=0;
    int k=0;
    for(;k+3<cnt;k+=4){
      acc += p[k]+p[k+1]+p[k+2]+p[k+3];
    }
    for(;k<cnt;k++) acc += p[k];
    dE += 2*delta*acc + 4*cnt;
  }
  return dE;
}

static inline void apply(int i){
  int delta=-2*x[i];
  int nd=ndivs[i];
  for(int q=0;q<nd;q++){
    int d=divs[i][q];
    int base=offs[d]+i/d-1;
    int cnt=Md[d]-i/d+1;
    int *p=S+base;
    for(int k=0;k<cnt;k++) p[k]+=delta;
  }
  x[i]=-x[i];
}

static void descend(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++){
      int dE=deltaE(i);
      if(dE<0){ apply(i); E+=dE; improved=1; }
    }
  }
}

static void save_best(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void consider(void){
  if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; }
}

int main(int argc,char**argv){
  rngstate = argc>1?strtoull(argv[1],0,10):88172645463325252ULL;
  double tlim = argc>2?atof(argv[2]):10.0;
  const char*out = argc>3?argv[3]:"/work/sa2_best.txt";
  int sweeps = argc>4?atoi(argv[4]):4000;
  setup();
  clock_t start=clock();
  bestE=1LL<<62;
  for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  x[1]=1;
  buildS();
  long long flips=0; int cycles=0;
  while(1){
    cycles++;
    /* start: random restart or from best */
    if(cycles>1){
      if(rnd()&1){ for(int i=1;i<=N;i++) x[i]=bestx[i]; }
      else { for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; x[1]=1; }
      buildS();
    }
    double T0 = 250.0 + (double)(rnd()%600);   /* 250..850 */
    double T1 = 0.15 + (double)(rnd()%50)/100.0; /* 0.15..0.65 */
    double lr = log(T1/T0);
    int runbest=0;
    for(int sw=0;sw<sweeps;sw++){
      double T = T0*exp(lr*(double)sw/(double)sweeps);
      double invT = 1.0/T;
      for(int k=0;k<N;k++){
        int i=1+(int)(rnd()%(unsigned)N);
        int dE=deltaE(i);
        if(dE<=0){ apply(i); E+=dE; }
        else {
          double u = (double)dE*invT*256.0;
          if(u < EXPTABSZ){
            if(rndd() < exptab[(int)u]){ apply(i); E+=dE; }
          }
        }
        flips++;
      }
      if(E<bestE){ consider(); save_best(out); fprintf(stderr,"best %lld cyc %d sw %d\n",bestE,cycles,sw);}
      if(((clock()-start)/(double)CLOCKS_PER_SEC)>tlim) goto polish;
    }
    /* polish current state */
    descend();
    if(E<bestE){ consider(); save_best(out); fprintf(stderr,"best %lld (polish) cyc %d\n",bestE,cycles); }
  }
polish:
  for(int i=1;i<=N;i++) x[i]=bestx[i];
  buildS();
  descend();
  if(E<bestE) consider();
  save_best(out);
  fprintf(stderr,"FINAL best E=%lld cycles=%d flips=%lld\n",bestE,cycles,flips);
  return 0;
}
