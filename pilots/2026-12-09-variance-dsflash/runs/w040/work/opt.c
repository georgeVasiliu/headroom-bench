#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Ld[N+1], off[N+1];
static int Sarr[6000], Suf[6000];
static signed char x[N+1];
static int divs[N+1][40], ndiv[N+1];
static long long E;
static int primes[200], nprimes;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void init(void){
  int o=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=o; o+=Ld[d]+2; }
  for(int p=1;p<=N;p++){ ndiv[p]=0; for(int d=1;d<=p;d++) if(p%d==0) divs[p][ndiv[p]++]=d; }
  nprimes=0;
  for(int p=2;p<=N;p++){ int is=1; for(int q=2;q*q<=p;q++) if(p%q==0){is=0;break;} if(is) primes[nprimes++]=p; }
}

static long long computeE(void){
  long long tot=0;
  for(int d=1;d<=N;d++){ int t=0,b=off[d],L=Ld[d];
    for(int i=1;i<=L;i++){ t+=x[d*i]; Sarr[b+i]=t; tot+=(long long)t*t; }
    int s=0;
    for(int i=L;i>=1;i--){ s+=Sarr[b+i]; Suf[b+i]=s; }
  }
  return tot;
}

static inline long long flipdelta(int p){
  long long delta=0; int xp=x[p];
  for(int k=0;k<ndiv[p];k++){
    int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    delta += -4LL*xp*Suf[b+i] + 4LL*(L-i+1);
  }
  return delta;
}

static void doflip(int p){
  int xp=x[p];
  for(int k=0;k<ndiv[p];k++){
    int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    int c=-2*xp;
    for(int m=i;m<=L;m++){ Sarr[b+m]+=c; Suf[b+m]+=c*(L-m+1); }
    int cc=c*(L-i+1);
    for(int m=1;m<i;m++) Suf[b+m]+=cc;
  }
  x[p]=-xp;
}

/* ---------- multiplicative search ---------- */
static signed char psign[N+1];
static int spf[N+1];
static void genmul(void){
  x[1]=1;
  for(int n=2;n<=N;n++) x[n]=x[n/spf[n]]*psign[spf[n]];
}
static long long mulE(void){
  genmul();
  return computeE();
}

static void savebest(const char *fn, long long e){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  FILE*g=fopen("/work/bestval.txt","w"); fprintf(g,"%lld\n",e); fclose(g);
}

static int loadx(const char*fn){
  FILE*f=fopen(fn,"r");
  if(!f) return 0;
  int n=0,c;
  while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) x[++n]= (c=='+')?1:-1; } }
  fclose(f);
  return n==N;
}

int main(int argc,char**argv){
  init();
  rs = argc>1 ? strtoull(argv[1],0,10) : 12345;
  rs = rs*2654435761u + 1; if(!rs) rs=88172645463325252ULL;
  double seconds = argc>2 ? atof(argv[2]) : 10.0;
  int mode = argc>3 ? atoi(argv[3]) : 0;
  const char* out = argc>4 ? argv[4] : "/work/best.txt";
  const char* in  = argc>5 ? argv[5] : NULL;

  clock_t t0=clock();
  if(in && loadx(in)){ }
  else { for(int i=1;i<=N;i++) x[i] = (i%2)?1:-1; }
  E = computeE();

  /* prime sieve for multiplicative */
  for(int i=1;i<=N;i++) spf[i]=i;
  for(int i=2;i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;

  long long bestE = E;
  signed char bestx[N+1]; memcpy(bestx,x,sizeof x);

  if(mode==0 || mode==1){
    /* multiplicative hill climbing with random restarts */
    for(int restart=0; restart<400; restart++){
      if((double)(clock()-t0)/CLOCKS_PER_SEC > seconds*0.35) break;
      for(int p=2;p<=N;p++) psign[p] = (rnd()&1)?1:-1;
      /* occasionally start from liouville */
      if(restart==0) for(int p=2;p<=N;p++) psign[p]=-1;
      for(int p=2;p<=N;p++) if(spf[p]!=p) psign[p]=1;
      genmul();
      long long cur=mulE();
      int improved=1;
      while(improved){
        improved=0;
        for(int t=0;t<nprimes;t++){
          int p=primes[(t + (int)(rnd()%nprimes))%nprimes];
          psign[p]=-psign[p]; genmul(); long long v=computeE();
          if(v<cur){ cur=v; improved=1; if(v<bestE){ bestE=v; memcpy(bestx,x,sizeof x); savebest(out,v);} }
          else psign[p]=-psign[p];
        }
      }
      if(cur<bestE){ bestE=cur; memcpy(bestx,x,sizeof x); savebest(out,bestE); }
    }
    memcpy(x,bestx,sizeof x); E=computeE();
    fprintf(stderr,"after mul: E=%lld\n",E);
  }
  if(mode==0 || mode==2){
    if(in) { loadx(in); E=computeE(); bestE=E; memcpy(bestx,x,sizeof x);}
    else if(bestE<1e18){ memcpy(x,bestx,sizeof x); E=computeE(); }
    /* simulated annealing */
    double T0 = argc>6?atof(argv[6]):30.0, T1=argc>7?atof(argv[7]):0.05;
    long long steps=0;
    int fails=0;
    while(1){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>seconds) break;
      double frac = el/seconds;
      double T = T0*pow(T1/T0, frac);
      int p = 1 + (int)(rnd()%N);
      long long d = flipdelta(p);
      int acc = 0;
      if(d<=0) acc=1;
      else if(T>0.001 && rndd() < exp(-(double)d/T)) acc=1;
      if(acc){ doflip(p); E+=d; steps++; if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); savebest(out,bestE);} }
    }
    fprintf(stderr,"anneal: E=%lld best=%lld\n",E,bestE);
    /* final greedy descent */
    memcpy(x,bestx,sizeof x); E=computeE();
    int imp=1;
    while(imp){ imp=0;
      for(int p=1;p<=N;p++){ long long d=flipdelta(p); if(d<0){ doflip(p); E+=d; imp=1; } }
    }
    if(E<bestE){ bestE=E; savebest(out,bestE); }
    fprintf(stderr,"final: E=%lld\n",bestE);
  }
  return 0;
}
