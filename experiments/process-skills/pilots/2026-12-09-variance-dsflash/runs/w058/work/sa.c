#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
static int a[N], bestA[N];
static int C[N];
static long bestE;
static unsigned long long rs = 0x243F6A8885A308D3ULL;
static const char*BF="best_sa.txt";
static double tab[2100];

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long initE(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}

static inline int deltaFlip(int j){
  const int aj=a[j];
  const int lim = j<N-1-j?j:N-1-j;
  int A=0,B=0;
  for(int k=1;k<=lim;k++){ A += C[k]*(a[j+k]+a[j-k]); B += a[j-k]*a[j+k]; }
  int res = -4*aj*A + 8*(lim+B);
  if(j<N-1-j){
    const int hi=N-1-j;
    for(int k=j+1;k<=hi;k++) res += 4 - 4*aj*C[k]*a[j+k];
  } else {
    for(int k=N-j;k<=j;k++) res += 4 - 4*aj*C[k]*a[j-k];
  }
  return res;
}

static inline void doflip(int j){
  const int aj=a[j];
  for(int k=1;k<N;k++){
    int lo = (j-k>=0)? a[j-k]:0;
    int hi = (j+k<N)? a[j+k]:0;
    C[k] -= 2*aj*(lo+hi);
  }
  a[j] = -aj;
}

static void saveBest(void){
  FILE *f=fopen(BF,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadSeq(const char*name,int*out){
  FILE*f=fopen(name,"r"); if(!f) return 0;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') out[i++]=1; else if(c=='-') out[i++]=-1; }
  fclose(f); return i==N;
}
static void buildTab(double T){
  tab[0]=1.0;
  for(int i=1;i<2100;i++){ double x=(4.0*i)/T; tab[i]= x>50.0?0.0:exp(-x); }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  double T0 = argc>2?atof(argv[2]):20.0;
  double T1 = argc>3?atof(argv[3]):0.2;
  long cycle = argc>4?atol(argv[4]):2000000;
  double randfrac = argc>5?atof(argv[5]):0.0;
  { const char*e=getenv("BF"); if(e) BF=e; }
  rs ^= (unsigned long long)time(NULL)*1000003ULL ^ ((unsigned long long)(now()*1e6)*2654435761ULL);
  for(int i=0;i<20;i++) xr();

  int seed[N]; int haveSeed=0;
  if(loadSeq("seed_best.txt",seed)) haveSeed=1;
  if(loadSeq(BF,seed)) haveSeed=2;
  bestE=1L<<60;
  if(haveSeed){ memcpy(a,seed,sizeof(a)); long e=initE(); bestE=e; memcpy(bestA,a,sizeof(a)); saveBest(); }
  else { for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; bestE=initE(); memcpy(bestA,a,sizeof(a)); saveBest(); }

  double t0=now();
  long runs=0,tot=0;
  while(now()-t0<tlimit){
    if(runs==0 && haveSeed) memcpy(a,seed,sizeof(a));
    else if(!haveSeed || rnd01()<randfrac) { for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; }
    else memcpy(a,bestA,sizeof(a));
    long curE=initE();
    if(curE<bestE){bestE=curE;memcpy(bestA,a,sizeof(a));saveBest();}
    double lastT=-1;
    for(long s=0;s<cycle;s++){
      double frac=(double)s/(double)cycle;
      double T=T0*pow(T1/T0,frac);
      if(T!=lastT){ if((s&65535)==0){ buildTab(T); lastT=T; } }
      int j=rndn(N);
      int d=deltaFlip(j);
      if(d<=0){ doflip(j); curE+=d; }
      else { int ix=d>>2; double p = ix<2100? tab[ix] : 0.0; if(rnd01()<p){ doflip(j); curE+=d; } }
      if(curE<bestE){ bestE=curE; memcpy(bestA,a,sizeof(a)); saveBest();
        if(getenv("VERB")) fprintf(stderr,"t=%.1f E=%ld T=%.2f\n",now()-t0,bestE,T); }
      if((s&1023)==0 && now()-t0>tlimit){ cycle=s; break; }
    }
    tot+=cycle; runs++;
  }
  printf("runs=%ld moves=%ld bestE=%ld F=%.4f rate=%.0f/s\n",runs,tot,bestE,(double)N*N/(2.0*bestE),tot/(now()-t0));
  saveBest();
  return 0;
}
