#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+2];
static int off[N+2], M[N+2];
static int *S, *Q;
static int divoff[N+2];
static int divd[20000], divk[20000];

static double T0;
static double elapsed(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){
  rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;
}
static inline int rndint(int n){ return (int)(rnd64()% (unsigned long long)n); }

static int totalS;
static void setup(void){
  int d,i,tot=0;
  for(d=1;d<=N;d++){ M[d]=N/d; off[d]=tot; tot+=M[d]+2; }
  totalS=tot;
  S=calloc(tot,sizeof(int));
  Q=calloc(tot,sizeof(int));
  int cnt=0;
  for(i=1;i<=N;i++){
    divoff[i]=cnt;
    for(d=1;d<=i;d++) if(i%d==0){ divd[cnt]=d; divk[cnt]=i/d; cnt++; }
  }
  divoff[N+1]=cnt;
}
static void computeS(void){
  int d,m;
  for(d=1;d<=N;d++){
    int t=0;
    for(m=1;m<=M[d];m++){ t+=x[m*d]; S[off[d]+m]=t; }
  }
}
static long long energy(void){
  long long e=0; int d,m;
  for(d=1;d<=N;d++) for(m=1;m<=M[d];m++){ long long v=S[off[d]+m]; e+=v*v; }
  return e;
}
static void computeQ(void){
  int d,m;
  for(d=1;d<=N;d++){
    int t=0;
    for(m=M[d];m>=1;m--){ t+=S[off[d]+m]; Q[off[d]+m]=t; }
    Q[off[d]]=t;
  }
}
static inline int hval(int i){
  int h=0,j;
  for(j=divoff[i];j<divoff[i+1];j++) h+=Q[off[divd[j]]+divk[j]];
  return h;
}
static double bestE;
static int bestx[N+2];

static void record(long long e){
  if((double)e<bestE){
    bestE=(double)e;
    memcpy(bestx,x,sizeof(int)*(N+2));
    FILE *f=fopen("/work/best.txt","w");
    int i;
    for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
  }
}
/* flip bit i, update S and return delta in energy */
static inline long long flip(int i){
  int h=hval(i);
  long long delta=-4LL*x[i]*h;
  int xi=x[i];
  int j,d,k,m;
  for(j=divoff[i];j<divoff[i+1];j++){
    d=divd[j]; k=divk[j];
    for(m=k;m<=M[d];m++) S[off[d]+m]-=2*xi;
  }
  x[i]=-xi;
  return delta;
}
int main(int argc,char**argv){
  double limit = argc>1?atof(argv[1]):60.0;
  rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
  int mode = argc>3?atoi(argv[3]):0;
  setup();
  bestE=1e18;
  int i;
  /* init: alternating-ish random blocks per mode */
  if(mode==0){ for(i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1; }
  else { for(i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1; }
  computeS();
  long long Ecur=energy();
  record(Ecur);
  double Tlim=elapsed()+limit;
  long long iters=0;
  while(elapsed()<Tlim){
    /* descent */
    int improved=1;
    while(improved){
      improved=0;
      computeQ();
      int bi=-1; long long bd=0;
      for(i=1;i<=N;i++){
        long long d=-4LL*x[i]*hval(i);
        if(d<bd){ bd=d; bi=i; }
      }
      if(bi>0){ Ecur+=flip(bi); improved=1; iters++; }
    }
    if(Ecur<bestE) record(Ecur);
    if(iters%20==0){ fprintf(stderr,"E=%lld best=%lld t=%.1f\n",Ecur,(long long)bestE,elapsed()); }
    /* perturbation: restart from best with k random flips, or continue from current */
    int k;
    if((rnd64()%3)==0){ memcpy(x,bestx,sizeof(int)*(N+2)); computeS(); Ecur=energy(); }
    int r=rndint(100);
    k = 1 + (r<60? rndint(4) : (r<95? rndint(20): rndint(60)));
    for(int t=0;t<k;t++){ int p=1+rndint(N); Ecur+=flip(p); }
  }
  if(Ecur<bestE) record(Ecur);
  printf("final E=%lld best=%lld\n",Ecur,(long long)bestE);
  return 0;
}
