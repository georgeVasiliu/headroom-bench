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
static short *ov;        /* ov[i*(N+1)+j] = overlap(i,j), i!=j */
static double exptab[8192];
static int dEarr[N+1];

static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate;}
static inline double rndd(void){ return (rnd()>>11) * (1.0/9007199254740992.0); }

static int gcdi(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }

static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Md[d]=N/d; offs[d]=tot; tot+=Md[d]; }
  S=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++){ ndivs[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndivs[i]++]=d; }
  for(int k=0;k<8192;k++) exptab[k]=exp(-(double)k/256.0);
  ov=malloc(sizeof(short)*(N+1)*(N+1));
  memset(ov,0,sizeof(short)*(N+1)*(N+1));
  for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){
    int g=gcdi(i,j); int s=0;
    int a=i/g, b=j/g; int mx=(a>b?a:b); /* max(i/d,j/d) = g*mx when d = g/e ... handle below */
    for(int q=0;q<ndivs[g];q++){
      int d=divs[g][q];
      int mi=i/d, mj=j/d; int m=(mi>mj?mi:mj);
      int c=Md[d]-m+1; if(c>0) s+=c;
    }
    ov[i*(N+1)+j]=s; ov[j*(N+1)+i]=s;
  }
}

static void buildS(void){
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=Md[d];m++){ t+=x[m*d]; S[offs[d]+m-1]=t; } }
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
    int acc=0,k=0;
    for(;k+3<cnt;k+=4) acc += p[k]+p[k+1]+p[k+2]+p[k+3];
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

static void descend1(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++){
      int dE=deltaE(i);
      if(dE<0){ apply(i); E+=dE; improved=1; }
    }
  }
}

/* 2-flip steepest descent */
static void descend2(int maxmoves){
  for(int mv=0; mv<maxmoves; mv++){
    for(int i=1;i<=N;i++) dEarr[i]=deltaE(i);
    int bestd=0, bi=-1, bj=-1;
    for(int i=1;i<=N;i++) if(dEarr[i]<bestd){ bestd=dEarr[i]; bi=i; bj=-1; }
    for(int i=1;i<=N;i++){
      int di=dEarr[i];
      const short *ovr=ov+i*(N+1);
      for(int j=i+1;j<=N;j++){
        int delta = di + dEarr[j] + 8*x[i]*x[j]*(int)ovr[j];
        if(delta<bestd){ bestd=delta; bi=i; bj=j; }
      }
    }
    if(bi<0) return;
    if(bj<0){ apply(bi); E+=bestd; }
    else { apply(bi); apply(bj); E+=bestd; }
  }
}

static void save_best(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void consider(const char*out){
  if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; save_best(out); }
}

int main(int argc,char**argv){
  rngstate = argc>1?strtoull(argv[1],0,10):88172645463325252ULL;
  double tlim = argc>2?atof(argv[2]):10.0;
  const char*out = argc>3?argv[3]:"/work/sa3_best.txt";
  int sweeps = argc>4?atoi(argv[4]):4000;
  long long thresh = argc>6?atoll(argv[6]):400;
  setup();
  clock_t start=clock();
  bestE=1LL<<62;
  int haveSeed=0;
  if(argc>5){
    FILE*f=fopen(argv[5],"r");
    if(f){
      char c; int i=1;
      while(i<=N && (c=fgetc(f))!=EOF){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
      fclose(f);
      if(i>N) haveSeed=1;
    }
  }
  if(!haveSeed){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  x[1]=1;
  buildS();
  if(haveSeed){ bestE=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; save_best(out); }
  long long flips=0; int cycles=0;
  while(1){
    cycles++;
    if(cycles>1){
      if(rnd()&1){ for(int i=1;i<=N;i++) x[i]=bestx[i]; }
      else { for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; x[1]=1; }
      buildS();
    }
    double T0 = 250.0 + (double)(rnd()%600);
    double T1 = 0.15 + (double)(rnd()%50)/100.0;
    double lr = log(T1/T0);
    for(int sw=0;sw<sweeps;sw++){
      double invT = exp(-lr*(double)sw/(double)sweeps)/T0;
      for(int k=0;k<N;k++){
        int i=1+(int)(rnd()%(unsigned)N);
        int dE=deltaE(i);
        if(dE<=0){ apply(i); E+=dE; }
        else {
          double u=(double)dE*invT*256.0;
          if(u<8192.0 && rndd()<exptab[(int)u]){ apply(i); E+=dE; }
        }
        flips++;
      }
      if(E<bestE){ consider(out); fprintf(stderr,"best %lld cyc %d sw %d\n",bestE,cycles,sw); }
      if(((clock()-start)/(double)CLOCKS_PER_SEC)>tlim) goto polish;
    }
    descend1();
    if(E<bestE){ consider(out); }
    if(E < bestE+(long long)thresh){
      descend2(2000);
      consider(out);
    }
    if(((clock()-start)/(double)CLOCKS_PER_SEC)>tlim) break;
  }
polish:
  for(int i=1;i<=N;i++) x[i]=bestx[i];
  buildS();
  descend1();
  descend2(5000);
  consider(out);
  save_best(out);
  fprintf(stderr,"FINAL best E=%lld cycles=%d flips=%lld\n",bestE,cycles,flips);
  return 0;
}
