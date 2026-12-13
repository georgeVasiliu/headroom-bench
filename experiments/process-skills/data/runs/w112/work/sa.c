#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 178
static int a[N];
static int bb[4*N+4];
#define B (bb+2*N)
static int C[N];
static int E;
static int besta[N]; static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double EXPT[4096]; /* index dE/T scaled */
static void compute_all(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static inline int deltaE(int i){
  int ai=B[i]; int dE=0;
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; dE += v*v - ai*C[k]*v; }
  return 4*dE;
}
static void apply(int i){
  int ai=B[i];
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; C[k] -= 2*ai*v; }
  B[i]=-ai; a[i]=-ai; E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static void savebest(void){ FILE*f=fopen("best_sa.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tl=argc>2?atof(argv[2]):10.0;
  double T0=argc>3?atof(argv[3]):100.0, T1=argc>4?atof(argv[4]):1.0;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  for(int i=0;i<4096;i++) EXPT[i]=exp(-(double)i*20.0/4095.0);
  clock_t t0=clock(); bestE=1<<30;
  while(1){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();}
    /* anneal with progress-based temperature */
    long long steps=0;
    while(1){
      double prog=(double)(clock()-t0)/CLOCKS_PER_SEC/tl;
      if(prog>=1.0) break;
      /* each restart covers a slice of the schedule */
      double T=T0*pow(T1/T0, prog);
      for(int inner=0; inner<20000; inner++){
        int i=rnd()%N;
        int d=deltaE(i);
        if(d<=0){ apply(i); }
        else {
          double x=d/T; if(x<20.0){ int idx=(int)(x*4095.0/20.0); if((rnd()>>11)*1.0/9007199254740992.0 < EXPT[idx]) apply(i);} }
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();
          fprintf(stderr,"E %d score %lld t %.1f T %.1f\n",bestE,15842000000LL/bestE,(double)(clock()-t0)/CLOCKS_PER_SEC,T);}
        steps++;
      }
      if(prog>=1.0) break;
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
    break; /* single anneal */
  }
  printf("best E %d score %lld\n",bestE,15842000000LL/bestE);
}
