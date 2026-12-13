#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define N 650
static int x[N+1];
static short S[651*651];      /* S[d*651+m] */
static int M[651];
static int64_t E;
static int divs[651][32], ndiv[651];

static uint64_t rng_state;
static inline uint64_t rnd64(void){ uint64_t z=(rng_state+0x9E3779B97F4A7C15ULL); rng_state=z;
  z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static void setup_divs(void){
  memset(ndiv,0,sizeof(ndiv));
  for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
  for(int d=1;d<=N;d++) M[d]=N/d;
}
static int64_t compute_E(void){
  int64_t e=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; S[d*651+i/d]=(short)t; e+=(int64_t)t*t; } }
  return e;
}
static inline int64_t delta(int i){
  int old=x[i]; int64_t dl=0;
  for(int k=0;k<ndiv[i];k++){ int d=divs[i][k]; int base=d*651; int j=i/d;
    for(int m=j;m<=M[d];m++) dl += 4 - 4*old*S[base+m]; }
  return dl;
}
static inline void apply(int i){
  int old=x[i];
  for(int k=0;k<ndiv[i];k++){ int d=divs[i][k]; int base=d*651; int j=i/d;
    for(int m=j;m<=M[d];m++){ int s=S[base+m]; int ns=s-2*old; E+=(int64_t)ns*ns-(int64_t)s*s; S[base+m]=(short)ns; } }
  x[i]=-old;
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f){ fprintf(stderr,"cannot open %s\n",path); return 0; }
  int c,k=0;
  while((c=fgetc(f))!=EOF && k<N){ if(c=='+'||c=='-'){ x[++k]=(c=='-')?-1:1; } }
  fclose(f); if(k!=N){ fprintf(stderr,"bad seed len %d\n",k); return 0;} return 1;
}
static void save(const char*path,int64_t e){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int64_t bestE; static int bestx[N+1];
static void note(const char*path){
  if(E<bestE){ bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N); save(path,E); }
}
/* greedy first/best improvement descent */
static int64_t descend(void){
  int improved=1;
  while(improved){ improved=0;
    for(int i=1;i<=N;i++){ int64_t dl=delta(i); if(dl<0){ apply(i); improved=1; } }
  }
  return E;
}
int main(int argc,char**argv){
  /* args: seed T0 T1 iters outfile [infile] */
  uint64_t seed = argc>1?strtoull(argv[1],0,10):12345;
  double T0 = argc>2?atof(argv[2]):8.0, T1 = argc>3?atof(argv[3]):0.05;
  long iters = argc>4?atol(argv[4]):2000000;
  const char*out = argc>5?argv[5]:"best.txt";
  setup_divs();
  if(argc>6){ load(argv[6]); } else { for(int i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
  rng_state = seed?seed:1;
  E=compute_E();
  bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N);
  descend(); note(out);
  fprintf(stderr,"start E=%lld\n",(long long)E);
  for(long it=0; it<iters; it++){
    double frac=(double)it/(double)iters;
    double T=T0*pow(T1/T0,frac);
    int i=1+(int)(rndd()*N);
    int64_t dl=delta(i);
    if(dl<=0 || rndd()<exp(-(double)dl/T)){ apply(i); if(E<bestE) note(out); }
  }
  descend(); note(out);
  /* verify */
  int64_t chk=compute_E();
  fprintf(stderr,"final E=%lld chk=%lld best=%lld\n",(long long)E,(long long)chk,(long long)bestE);
  return 0;
}
