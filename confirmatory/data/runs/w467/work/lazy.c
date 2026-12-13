#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int32_t *M; static int64_t x[N],g[N],bestx[N],xo[N],go[N],bestE,curE;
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
static void save(const char*p,const int64_t*xs){FILE*f=fopen(p,"w");for(int i=0;i<N;i++)fputc(xs[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int B=12; static int64_t xa[40],ga[40],h[40]; static int32_t Bl[40*40];
static inline uint32_t winopt(int p){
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
  return bestT;
}
static int inq[N]; static int qu[N*8]; static int qh,qt;
static inline void push(int p){if(p<0||p+B>N)return;if(!inq[p]){inq[p]=1;qu[qt++]=p;}}
static void lazyls(void){
  qh=0;qt=0;memset(inq,0,sizeof inq);
  // full scan
  for(int p=0;p+B<=N;p++)push(p);
  while(qh<qt){
    int p=qu[qh++];inq[p]=0;
    uint32_t mask=winopt(p);
    if(mask){for(int a=0;a<B;a++)if(mask>>a&1){int i=p+a;for(int q=i-B+1;q<=i;q++)push(q);}}
    if(qt>N*8-80)break;
  }
}
int main(int argc,char**argv){
  TL=argc>1?atof(argv[1]):30.0; int seed=argc>2?atoi(argv[2]):1; B=argc>3?atoi(argv[3]):12;
  double acc=argc>4?atof(argv[4]):0.0;
  rs^=(uint64_t)seed*0x9E3779B97F4A7C15ULL;
  buildM(); t0=now();
  FILE*f=fopen("best.txt","r");int c;
  for(int i=0;i<N;i++){do{c=fgetc(f);}while(c==' '||c=='\n'||c=='\t');x[i]=(c=='+')?1:-1;}fclose(f);
  setg(); lazyls(); curE=energy(); bestE=curE; memcpy(bestx,x,sizeof x); save("best.txt",bestx);
  fprintf(stderr,"start E=%lld B=%d\n",(long long)bestE,B);fflush(stderr);
  long long it=0; double tlast=now();
  while(now()-t0<TL){
    memcpy(xo,x,sizeof x);memcpy(go,g,sizeof g);int64_t Eo=curE;
    double r=urand();int k;
    if(r<0.70)k=2+(int)(urand()*urand()*14);
    else if(r<0.93)k=1+(int)(urand()*urand()*60);
    else k=1+(int)(urand()*180);
    if(k>=N)k=N-1;
    if(urand()<0.4){ // contiguous block
      int L=k; int s=(int)(urand()*(N-L)); if(s+L>N)s=N-L;
      for(int i=s;i<s+L;i++)flip(i);
      for(int i=s;i<s+L;i++)for(int q=i-B+1;q<=i;q++)push(q);
      qh=0;qt=0;memset(inq,0,sizeof inq);
      for(int i=s;i<s+L;i++)for(int q=i-B+1;q<=i;q++)push(q);
    } else {
      qh=0;qt=0;memset(inq,0,sizeof inq);
      for(int t=0;t<k;t++){int i=(int)(rnd()%(uint64_t)N);flip(i);for(int q=i-B+1;q<=i;q++)push(q);}
    }
    while(qh<qt){int p=qu[qh++];inq[p]=0;uint32_t mask=winopt(p);
      if(mask){for(int a=0;a<B;a++)if(mask>>a&1){int i=p+a;for(int q=i-B+1;q<=i;q++)push(q);}}
      if(qt>N*8-80)break;}
    int64_t e=energy();
    if(e<bestE){bestE=e;memcpy(bestx,x,sizeof x);save("best.txt",bestx);
      if(now()-tlast>1.0){fprintf(stderr,"E=%lld t=%.1f it=%lld\n",(long long)bestE,now()-t0,it);fflush(stderr);tlast=now();}}
    if(e<=Eo+(int64_t)acc) curE=e; else {memcpy(x,xo,sizeof x);memcpy(g,go,sizeof g);curE=Eo;}
    it++;
  }
  fprintf(stderr,"final E=%lld iters=%lld\n",(long long)bestE,it);save("best.txt",bestx);
  return 0;
}
