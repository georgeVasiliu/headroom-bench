#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NM1 (N-1)

static signed char a[N];
static int C[N];
static long long E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

#define ET 8193
static double exptab[ET];
static inline double EXPQ(double x){
  if(x>=20.0) return 0.0;
  double y=x*(double)(ET-1)/20.0;
  int i=(int)y;
  double f=y-(double)i;
  return exptab[i]*(1.0-f)+exptab[i+1]*f;
}

static signed char besta[N];
static long long bestE;

static void compute_all(void){
  E=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
    C[k]=c;
    E+=(long long)c*c;
  }
}

static inline long long flip_delta(int i){
  long long de=0;
  for(int k=1;k<N;k++){
    int d=0;
    if(i+k<N) d-=2*a[i]*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*a[i];
    int nv=C[k]+d;
    de += (long long)nv*nv - (long long)C[k]*C[k];
  }
  return de;
}

static inline void do_flip(int i){
  for(int k=1;k<N;k++){
    int d=0;
    if(i+k<N) d-=2*a[i]*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*a[i];
    C[k]+=d;
  }
  a[i]=(signed char)(-a[i]);
  /* recompute E incrementally is expensive; instead maintain E */
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

static void randomize(void){
  for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  compute_all();
}

static void save_best(const char *fn){
  FILE *f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  for(int i=0;i<ET;i++) exptab[i]=exp(-20.0*(double)i/(double)(ET-1));
  long long seed = argc>1? atoll(argv[1]) : 12345;
  double T0 = argc>2? atof(argv[2]) : 60.0;
  double T1 = argc>3? atof(argv[3]) : 0.4;
  long long iters = argc>4? atoll(argv[4]) : 2000000;
  const char *out = argc>5? argv[5] : "best.txt";
  rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)(seed*2654435761ULL+1234567ULL);
  for(int i=0;i<100;i++) xr();

  bestE = 1LL<<60;
  // read existing best if present
  {
    FILE *f=fopen(out,"r");
    if(f){
      int cnt=0; int ch;
      signed char tmp[N];
      while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<N) tmp[cnt]= (ch=='+')?1:-1; cnt++; } }
      fclose(f);
      if(cnt==N){ memcpy(a,tmp,N); compute_all(); if(E<bestE){bestE=E; memcpy(besta,a,N);} }
    }
  }

  long long total_flips=0;
  int restart=0;
  while(total_flips < iters){
    randomize();
    if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(out); }
    // anneal
    long long len = argc>6? atoll(argv[6]) : 300000;
    double lr = log(T1/T0);
    for(long long t=0;t<len && total_flips<iters;t++,total_flips++){
      double T = T0*exp(lr*(double)t/(double)len);
      int i = (int)(xr()%(unsigned)N);
      long long de = flip_delta(i);
      if(de<=0 || rnd() < EXPQ((double)de/T)){
        do_flip(i);
        if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(out);
          fprintf(stderr,"new best E=%lld (restart %d t=%lld)\n",bestE,restart,t); }
      }
    }
    restart++;
  }
  fprintf(stderr,"final bestE=%lld\n",bestE);
  save_best(out);
  return 0;
}
