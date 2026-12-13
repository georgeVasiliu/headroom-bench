#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define N 650

static int32_t A[N*N];
static int8_t x[N];
static int32_t g[N];
static int32_t diag[N];
static int64_t Ecur;

static uint64_t rs;
static inline uint64_t nextr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (nextr()>>11)*(1.0/9007199254740992.0); }

void buildA(){
  for(int d=1; d<=N; d++){
    int M=N/d;
    for(int i=d; i<=N; i+=d){
      for(int j=d; j<=N; j+=d){
        int mx = i>j?i:j;
        A[(i-1)*N+(j-1)] += (int32_t)(N/d - mx/d + 1);
      }
    }
  }
  for(int i=0;i<N;i++) diag[i]=A[i*N+i];
}

void recompute(){
  int64_t e=0;
  for(int i=0;i<N;i++){ g[i]=0; }
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) g[i]+=A[i*N+j]*x[j];
  for(int i=0;i<N;i++) e += (int64_t)x[i]*g[i];
  Ecur=e;
}

static inline int32_t delta(int i){ return -4*x[i]*g[i] + 4*diag[i]; }
static inline void flip(int i){
  int xi=x[i];
  x[i]=-xi;
  for(int j=0;j<N;j++) g[j] -= 2*xi*A[i*N+j];
}

void greedy_descent(){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=0;i<N;i++){
      int32_t d=delta(i);
      if(d<0){ flip(i); Ecur+=d; improved=1; }
    }
  }
}

int64_t energy_of(int8_t*xx){
  int64_t e=0;
  for(int d=1; d<=N; d++){ int64_t t=0; for(int i=d;i<=N;i+=d){ t+=xx[i-1]; e+=t*t; } }
  return e;
}

void print_sol(FILE*f){ for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); }

int main(int argc,char**argv){
  // args: mode seed T0 T1 iters outfile
  int mode=atoi(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+12345; 
  double T0=atof(argv[3]), T1=atof(argv[4]); long iters=atol(argv[5]); const char*outf=argv[6];
  if(rs==0) rs=88172645463325252ULL;
  buildA();
  // init random
  for(int i=0;i<N;i++) x[i]= (nextr()&1)?1:-1;
  if(mode==2){ // alternating
    for(int i=0;i<N;i++) x[i]= (i&1)?-1:1;
  }
  recompute();
  int64_t Ebest=Ecur; int8_t best[N]; memcpy(best,x,N);
  if(mode==0||mode==1||mode==2){
    double T=T0;
    double cool=pow(T1/T0, 1.0/(double)iters);
    for(long it=0; it<iters; it++){
      int i=nextr()%N;
      int32_t d=delta(i);
      if(d<=0 || urand() < exp(-(double)d/T)){ flip(i); Ecur+=d; if(Ecur<Ebest){Ebest=Ecur; memcpy(best,x,N);} }
      T*=cool;
      if(T<1e-3) T=1e-3;
    }
    memcpy(x,best,N); recompute(); greedy_descent();
    if(Ecur<Ebest){Ebest=Ecur; memcpy(best,x,N);}
  }
  printf("%ld %s\n",(long)Ebest,outf);
  FILE*f=fopen(outf,"w"); memcpy(x,best,N); print_sol(f); fclose(f);
  fprintf(stderr,"check %ld\n",(long)energy_of(best));
  return 0;
}
