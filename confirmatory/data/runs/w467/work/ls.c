#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int64_t *W; static int64_t C0;
static int64_t x[N], L[N], bestx[N]; static int64_t bestE;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double urand(){return (rnd()>>11)*(1.0/9007199254740992.0);}

static void buildW(void){
  W=calloc((size_t)N*N,sizeof(int64_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=2;l<=K;l++){int64_t c=K-l+1;int j=l*d-1;
      for(int k=1;k<l;k++) W[(k*d-1)*N+j]+=c;}}
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)W[j*N+i]=W[i*N+j];
  C0=0;for(int d=1;d<=N;d++){int64_t K=N/d;C0+=K*(K+1)/2;}
}
static void setL(void){for(int i=0;i<N;i++){int64_t s=0;int64_t*row=W+i*N;for(int j=0;j<N;j++)s+=row[j]*x[j];L[i]=s;}}
static int64_t energy(void){int64_t s=C0;for(int i=0;i<N;i++)s+=x[i]*L[i];return s;}
static inline void flip(int i){int64_t xi=x[i];int64_t*row=W+i*N;
  for(int j=0;j<N;j++)L[j]-=2*row[j]*xi; x[i]=-xi;}
static void descend(void){
  for(;;){int bi=-1;int64_t bv=0;
    for(int i=0;i<N;i++){int64_t v=x[i]*L[i];if(v>bv){bv=v;bi=i;}}
    if(bi<0)return; flip(bi);}
}
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void save(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double TL=argc>1?atof(argv[1]):30.0;
  int seed=argc>2?atoi(argv[2]):1; rs^=(uint64_t)seed*0x9E3779B97F4A7C15ULL;
  buildW();
  double t0=now();
  // seed 0: Thue-Morse shifted
  int seedmode=argc>3?atoi(argv[3]):0;
  if(seedmode==0){for(int i=0;i<N;i++){int n=i;int p=__builtin_popcount(n);x[i]=(p&1)?-1:1;}}
  else {for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1;}
  setL(); descend(); bestE=energy(); memcpy(bestx,x,sizeof x);
  printf("seed E=%lld\n",(long long)bestE);fflush(stdout);
  long long it=0;
  while(now()-t0<TL){
    // perturb from best
    memcpy(x,bestx,sizeof x); setL();
    int k=1+(int)(urand()*urand()*40);
    for(int t=0;t<k;t++){int i=(int)(urand()*N); if(i>=N)i=N-1; flip(i);}
    descend();
    int64_t e=energy();
    if(e<bestE){bestE=e;memcpy(bestx,x,sizeof x);save("best.txt");printf("it=%lld E=%lld t=%.1f\n",it,(long long)bestE,now()-t0);fflush(stdout);}
    it++;
  }
  printf("final best E=%lld iters=%lld\n",(long long)bestE,it);
  save("best.txt");
  return 0;
}
