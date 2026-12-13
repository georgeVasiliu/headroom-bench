#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 650
static int32_t *M; // full symmetric, with diagonal
static int64_t x[N], g[N], bestx[N], bestE;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void buildM(void){
  M=calloc((size_t)N*N,sizeof(int32_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=1;l<=K;l++){int j=l*d-1;
      if(l==1){ M[j*N+j]+=K-l+1; continue; }
      int64_t c=K-l+1;
      for(int k=1;k<l;k++){int i=k*d-1; M[i*N+j]+=c; M[j*N+i]+=c;}
      M[j*N+j]+=K-l+1;
    }}
}
static void setg(void){for(int i=0;i<N;i++){int64_t s=0;int32_t*r=M+i*N;for(int j=0;j<N;j++)s+=(int64_t)r[j]*x[j];g[i]=s;}}
static int64_t energy(void){int64_t s=0;for(int i=0;i<N;i++)s+=x[i]*g[i];return s;}
static inline void flip(int i){int64_t xi=x[i];int32_t*r=M+i*N;for(int j=0;j<N;j++)g[j]-=2*(int64_t)r[j]*xi;x[i]=-xi;}
static void descend(void){for(;;){int bi=-1;int64_t bv=0;for(int i=0;i<N;i++){int64_t v=x[i]*g[i];if(v>bv){bv=v;bi=i;}}if(bi<0)return;flip(bi);}}
static void save(const char*p,const int64_t*xs){FILE*f=fopen(p,"w");for(int i=0;i<N;i++)fputc(xs[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}

static int B=14; static int64_t xa[32],ga[32]; static int32_t Bl[32*32]; static int64_t h[32];
/* optimize window starting at p, return 1 if improved */
static int winopt(int p){
  for(int a=0;a<B;a++){xa[a]=x[p+a];ga[a]=g[p+a];
    for(int c=0;c<B;c++)Bl[a*B+c]=M[(p+a)*N+(p+c)];}
  for(int a=0;a<B;a++)h[a]=0;
  int64_t S=0,Q=0; int64_t bestD=0; uint32_t bestT=0, T=0;
  uint32_t total=1u<<B;
  for(uint32_t k=1;k<total;k++){
    int a=__builtin_ctz(k);
    if(T>>a&1){ // remove
      Q-= 2*xa[a]*h[a] - Bl[a*B+a];
      S-= xa[a]*ga[a];
      for(int c=0;c<B;c++)h[c]-=(int64_t)Bl[c*B+a]*xa[a];
      T&=~(1u<<a);
    } else {
      Q+= 2*xa[a]*h[a] + Bl[a*B+a];
      S+= xa[a]*ga[a];
      for(int c=0;c<B;c++)h[c]+=(int64_t)Bl[c*B+a]*xa[a];
      T|=1u<<a;
    }
    int64_t D=-4*S+4*Q;
    if(D<bestD){bestD=D;bestT=T;}
  }
  if(bestD>=0)return 0;
  // apply bestT: g_j -= 2 sum_{a in T} M[p+a][j] x_a
  for(int a=0;a<B;a++) if(bestT>>a&1){
    int i=p+a; int64_t xi=x[i]; int32_t*r=M+i*N;
    for(int j=0;j<N;j++)g[j]-=2*(int64_t)r[j]*xi;
  }
  for(int a=0;a<B;a++) if(bestT>>a&1) x[p+a]=-x[p+a];
  return 1;
}
int main(int argc,char**argv){
  double TL=argc>1?atof(argv[1]):30.0; int seed=argc>2?atoi(argv[2]):1;
  int mode=argc>3?atoi(argv[3]):0; if(argc>4)B=atoi(argv[4]);
  rs^=(uint64_t)seed*0x9E3779B97F4A7C15ULL;
  buildM();
  double t0=now();
  if(mode==0){for(int i=0;i<N;i++){x[i]=(__builtin_popcount(i)&1)?-1:1;}}
  else if(mode==1){for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1;}
  else if(mode==2){FILE*f=fopen("best.txt","r");for(int i=0;i<N;i++){int c=fgetc(f);while(c==' '||c=='\n'||c=='\t')c=fgetc(f);x[i]=(c=='+')?1:-1;}fclose(f);}
  setg(); descend();
  // full sweeps until no improvement
  int imp=1; while(imp){imp=0;for(int p=0;p+B<=N;p++) if(winopt(p))imp=1;}
  bestE=energy(); memcpy(bestx,x,sizeof x); save("best.txt",bestx);
  printf("seed E=%lld B=%d\n",(long long)bestE,B);fflush(stdout);
  long long it=0;
  while(now()-t0<TL){
    memcpy(x,bestx,sizeof x); setg();
    int k=1+(int)(urand()*urand()*60);
    for(int t=0;t<k;t++){int i=(int)(urand()*N);if(i>=N)i=N-1;flip(i);}
    descend();
    imp=1;int rounds=0;
    while(imp&&rounds<4){imp=0;for(int p=0;p+B<=N;p++) if(winopt(p))imp=1;rounds++;}
    int64_t e=energy();
    if(e<bestE){bestE=e;memcpy(bestx,x,sizeof x);save("best.txt",bestx);
      printf("it=%lld E=%lld t=%.1f\n",it,(long long)bestE,now()-t0);fflush(stdout);}
    it++;
  }
  printf("final E=%lld iters=%lld\n",(long long)bestE,it);save("best.txt",bestx);
  return 0;
}
