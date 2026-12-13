#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int32_t *M; static int64_t x[N],g[N],bestx[N],curx[N],bestE;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static double t0,TL;
static void buildM(void){
  M=calloc((size_t)N*N,sizeof(int32_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=1;l<=K;l++){int j=l*d-1;int64_t c=K-l+1;
      for(int k=1;k<l;k++){int i=k*d-1;M[i*N+j]+=c;M[j*N+i]+=c;}
      M[j*N+j]+=c;}}
}
static void setg(void){for(int i=0;i<N;i++){int64_t s=0;int32_t*r=M+i*N;for(int j=0;j<N;j++)s+=(int64_t)r[j]*x[j];g[i]=s;}}
static int64_t energy(void){int64_t s=0;for(int i=0;i<N;i++)s+=x[i]*g[i];return s;}
static inline void flip(int i){int64_t xi=x[i];int32_t*r=M+i*N;for(int j=0;j<N;j++)g[j]-=2*(int64_t)r[j]*xi;x[i]=-xi;}
static void descend(void){for(;;){int bi=-1;int64_t bv=0;for(int i=0;i<N;i++){int64_t v=x[i]*g[i]-(int64_t)M[i*N+i];if(v>bv){bv=v;bi=i;}}if(bi<0)return;flip(bi);}}
static void save(const char*p,const int64_t*xs){FILE*f=fopen(p,"w");for(int i=0;i<N;i++)fputc(xs[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int B=12; static int64_t xa[40],ga[40],h[40]; static int32_t Bl[40*40];
static int winopt(int p){
  for(int a=0;a<B;a++){xa[a]=x[p+a];ga[a]=g[p+a];
    for(int c=0;c<B;c++)Bl[a*B+c]=M[(p+a)*N+(p+c)];}
  for(int a=0;a<B;a++)h[a]=0;
  int64_t S=0,Q=0,bestD=0; uint32_t bestT=0,T=0,total=1u<<B;
  for(uint32_t k=1;k<total;k++){
    int a=__builtin_ctz(k);
    if(T>>a&1){Q-=2*xa[a]*h[a]-Bl[a*B+a];S-=xa[a]*ga[a];for(int c=0;c<B;c++)h[c]-=(int64_t)Bl[c*B+a]*xa[a];T&=~(1u<<a);}
    else {Q+=2*xa[a]*h[a]+Bl[a*B+a];S+=xa[a]*ga[a];for(int c=0;c<B;c++)h[c]+=(int64_t)Bl[c*B+a]*xa[a];T|=1u<<a;}
    int64_t D=-4*S+4*Q; if(D<bestD){bestD=D;bestT=T;}
  }
  if(bestD>=0)return 0;
  for(int a=0;a<B;a++) if(bestT>>a&1){int i=p+a;int64_t xi=x[i];int32_t*r=M+i*N;for(int j=0;j<N;j++)g[j]-=2*(int64_t)r[j]*xi;}
  for(int a=0;a<B;a++) if(bestT>>a&1) x[p+a]=-x[p+a];
  return 1;
}
static void polish(int W,int maxr){int Bs=B;B=W;
  descend();
  for(int r=0;r<maxr;r++){int imp=0;
    if(r&1){for(int p=N-W;p>=0;p--){if(now()-t0>TL)break;if(winopt(p))imp=1;}}
    else {for(int p=0;p+W<=N;p++){if(now()-t0>TL)break;if(winopt(p))imp=1;}}
    if(!imp)break;}
  B=Bs;}
int main(int argc,char**argv){
  TL=argc>1?atof(argv[1]):30.0; int seed=argc>2?atoi(argv[2]):1; B=argc>3?atoi(argv[3]):12;
  double T0=argc>4?atof(argv[4]):200.0;
  rs^=(uint64_t)seed*0x9E3779B97F4A7C15ULL;
  buildM(); t0=now();
  FILE*f=fopen("best.txt","r");int c;
  for(int i=0;i<N;i++){do{c=fgetc(f);}while(c==' '||c=='\n'||c=='\t');x[i]=(c=='+')?1:-1;}fclose(f);
  setg(); polish(B,40);
  bestE=energy();memcpy(bestx,x,sizeof x);save("best.txt",bestx);
  fprintf(stderr,"start E=%lld\n",(long long)bestE);fflush(stderr);
  long long flips=0;
  while(now()-t0<TL){
    memcpy(x,bestx,sizeof x);setg();int64_t E=energy();
    double T=T0;
    while(T>1.0){
      for(int t=0;t<5000;t++){
        int i=(int)(rnd()%(uint64_t)N);
        int64_t dE=-4*x[i]*g[i]+4*(int64_t)M[i*N+i];
        if(dE<=0||urand()<exp(-(double)dE/T)){flip(i);E+=dE;}
      }
      flips+=5000;T*=0.96;
      if(now()-t0>TL)break;
    }
    if(now()-t0>TL)break;
    descend();polish(B,4);
    int64_t e=energy();
    if(e<bestE){bestE=e;memcpy(bestx,x,sizeof x);save("best.txt",bestx);
      fprintf(stderr,"E=%lld t=%.1f flips=%lld\n",(long long)bestE,now()-t0,flips);fflush(stderr);}
  }
  memcpy(x,bestx,sizeof x);setg();polish(B,40);
  int64_t e=energy(); if(e<bestE){bestE=e;memcpy(bestx,x,sizeof x);save("best.txt",bestx);}
  fprintf(stderr,"final E=%lld flips=%lld\n",(long long)bestE,flips);save("best.txt",bestx);
  return 0;
}
