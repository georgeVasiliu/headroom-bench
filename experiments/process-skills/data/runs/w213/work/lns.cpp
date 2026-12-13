#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <chrono>
#include <algorithm>
#include <vector>
using namespace std;
static const int N=650;
static int C[N][N]; static signed char x[N]; static int h[N]; static long long E;
static long long bE; static signed char bx[N];
static void saveBest(const char*p){FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void recompute(){ for(int i=0;i<N;i++){int s=0;const int*row=C[i]; for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; h[i]=s;} E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i]; }
static inline void flipk(int k){ int xk=x[k]; E-=4LL*(long long)xk*h[k]; const int*row=C[k]; for(int j=0;j<N;j++) if(j!=k) h[j]-=2*row[j]*xk; x[k]=-xk; }
static void descend(){ while(true){ int b=-1; long long bd=0; for(int k=0;k<N;k++){ long long d=-4LL*(long long)x[k]*h[k]; if(d<bd){bd=d;b=k;} } if(b<0)return; flipk(b);} }
static mt19937_64 rng;
static long long g_[16], ycur[16]; static int W[16]; static int kk;
// exact optimize over window W (size kk). returns improvement (<=0)
static long long blockOpt(){
  int k=kk;
  for(int t=0;t<k;t++){
    int p=W[t]; long long gp=h[p];
    for(int s=0;s<k;s++) if(s!=t) gp -= (long long)C[p][W[s]]*x[W[s]];
    g_[t]=gp;
  }
  // F(y)=2*sum g_t y_t + 2*sum_{p<q} C y_p y_q ; start all +1
  long long F=0;
  for(int t=0;t<k;t++) F+=2*g_[t];
  for(int t=0;t<k;t++) for(int s=t+1;s<k;s++) F+=2LL*C[W[t]][W[s]];
  long long bestF=F; int bestMask=0; int cur=F!=0?1:1; // placeholder
  long long yv[16]; for(int t=0;t<k;t++) yv[t]=1;
  for(int m=1;m<(1<<k);m++){
    int t=__builtin_ctz(m);
    long long yt=yv[t];
    long long s=0; for(int q=0;q<k;q++) if(q!=t) s+=(long long)C[W[t]][W[q]]*yv[q];
    F += -4*yt*(g_[t]+s);
    yv[t]=-yt;
    if(F<bestF){bestF=F;bestMask=m;}
  }
  if(bestF<0){
    for(int t=0;t<k;t++) if((bestMask>>t)&1) flipk(W[t]);
  }
  return bestF;
}
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  double TL=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"best.txt";
  const char*initf=argc>4?argv[4]:"";
  int K=argc>5?atoi(argv[5]):14;
  kk=K;
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[i*d-1][j*d-1]+= Nd-max(i,j)+1;}
  rng.seed(seed);
  auto t0=chrono::steady_clock::now();
  auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  FILE*f=fopen(initf,"r"); int n=0,ch; while((ch=fgetc(f))!=EOF){ if(ch=='+')x[n++]=1; else if(ch=='-')x[n++]=-1;} fclose(f);
  recompute(); descend(); bE=E; memcpy(bx,x,sizeof(x)); saveBest(out);
  fprintf(stderr,"start E=%lld\n",E);
  signed char cx[N]; long long cE=E;
  long long blocks=0, tries=0;
  while(el()<TL){
    // perturb
    int kp=3+(int)(rng()%8);
    for(int t=0;t<kp;t++) flipk(rng()%N);
    descend();
    for(int round=0; round<6 && el()<TL; round++){
      // choose window type
      int typ=rng()%4;
      if(typ==0){ int a=(int)(rng()%(N-K+1)); for(int t=0;t<K;t++) W[t]=a+t; }
      else if(typ==1){ // multiples of d
        int d=1+(int)(rng()%8); int cnt=0; for(int t=0;t<K;t++){ int p=(t+1)*d-1; if(p<N) W[cnt++]=p; } if(cnt<2) continue; kk=cnt;
      }
      else if(typ==2){ // top |h| random subset
        for(int t=0;t<K;t++){ int p; do{p=(int)(rng()%N); bool dup=false; for(int s=0;s<t;s++) if(W[s]==p)dup=true; if(!dup)break;}while(true); W[t]=p; }
      }
      else { for(int t=0;t<K;t++){ int p; do{p=(int)(rng()%N); bool dup=false; for(int s=0;s<t;s++) if(W[s]==p)dup=true; if(!dup)break;}while(true); W[t]=p; } }
      kk=K;
      long long r=blockOpt(); blocks++;
      if(r<0){ descend(); if(E<bE){ bE=E; memcpy(bx,x,sizeof(x)); saveBest(out); fprintf(stderr,"E=%lld t=%.2f blocks=%lld\n",bE,el(),blocks);} }
    }
    // acceptance: keep if better or equal to current anchor, else restore
    if(E<=cE){ cE=E; memcpy(cx,x,sizeof(x)); }
    else { memcpy(x,cx,sizeof(x)); recompute(); E=cE; }
    tries++;
  }
  fprintf(stderr,"final E=%lld blocks=%lld tries=%lld\n",bE,blocks,tries);
  saveBest(out); printf("%lld\n",bE);
  return 0;
}
