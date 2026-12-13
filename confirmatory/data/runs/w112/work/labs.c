#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N];
static long long C[N];
static long long E;
static int besta[N];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void compute_all(void){
  for(int k=1;k<N;k++){ long long s=0; for(int i=0;i+k<N;i++) s+=(long long)a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
/* apply flip at i */
static void apply(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int s=0;
    if(i+k<N) s+=a[i+k];
    if(i-k>=0) s+=a[i-k];
    long long d=-2LL*ai*s;
    C[k]+=d;
  }
  a[i]=-ai;
  E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
}
static long long deltaE(int i){
  int ai=a[i]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(i+k<N) s+=a[i+k];
    if(i-k>=0) s+=a[i-k];
    long long d=-2LL*ai*s;
    dE += 2*C[k]*d + d*d;
  }
  return dE;
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  double timelimit = argc>2?atof(argv[2]):30.0;
  rs = seed*2654435761ULL+88172645463325252ULL;
  for(int i=0;i<64;i++) rnd();
  clock_t t0=clock();
  bestE = 1LL<<60;
  long long iter=0;
  static int tabu[N];
  while(1){
    /* random start */
    for(int i=0;i<N;i++) a[i]= (rnd()&1)?1:-1;
    compute_all();
    memset(tabu,0,sizeof(tabu));
    long long it=0, noimp=0;
    while(noimp < 20000){
      it++; iter++;
      int bi=-1; long long bd=1LL<<60;
      for(int i=0;i<N;i++){
        if(tabu[i]>it) continue;
        long long d=deltaE(i);
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ bi = rnd()%N; }
      apply(bi);
      tabu[bi]=it+5+(rnd()%10);
      if(E<bestE){
        bestE=E; memcpy(besta,a,sizeof(a)); noimp=0;
        /* save */
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
        fputc('\n',f); fclose(f);
        fprintf(stderr,"iter %lld E %lld score %lld t %.1f\n", iter, bestE, 15842000000LL/bestE, (double)(clock()-t0)/CLOCKS_PER_SEC);
      } else noimp++;
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC > timelimit) break;
  }
  printf("best E %lld score %lld\n", bestE, 15842000000LL/bestE);
  return 0;
}
