#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
static int32_t W[N*N];
static int32_t D[N];
static int32_t H[N];
static int32_t X[N];
static int64_t Ecur;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }

static int64_t computeE(void){
  int64_t e=0;
  for(int i=0;i<N;i++) e+=D[i];
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) e+=2LL*W[i*N+j]*(int64_t)X[i]*X[j];
  return e;
}
static int64_t directE(void){
  int64_t E=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i-1]; E+=(int64_t)t*t; } }
  return E;
}
static void computeH(void){
  for(int i=0;i<N;i++){ int32_t s=0; const int32_t*r=W+i*N; for(int j=0;j<N;j++) s+=r[j]*X[j]; H[i]=s; }
}
static void flip(int i){
  int32_t xi=X[i]; X[i]=-xi; int32_t d=-2*xi;
  int32_t*r=W+i*N;
  for(int j=0;j<N;j++) H[j]+=r[j]*d;
  Ecur += -4LL*(int64_t)xi*(int64_t)H[i];
}
static void writebest(const int32_t*x,int64_t e,const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"bestE=%lld\n",(long long)e);
}
int main(int argc,char**argv){
  // gcd table & weights
  static int32_t divs[N+1][32]; static int nd[N+1];
  for(int i=1;i<=N;i++){ nd[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][nd[i]++]=d; }
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
    if(i==j){
      int64_t s=0; for(int k=0;k<nd[i];k++){ int d=divs[i][k]; s += N/d - i/d + 1; } D[i-1]=(int32_t)s;
    } else {
      int a=i,b=j,g; while(b){ g=a%b; a=b; b=g; } g=a;
      int64_t s=0; int mx = i>j?i:j;
      for(int k=0;k<nd[g];k++){ int d=divs[g][k]; s += N/d - mx/d + 1; }
      W[(i-1)*N+(j-1)]=(int32_t)s;
    }
  }
  int64_t seed = argc>1? atoll(argv[1]) : 1;
  double tl = argc>2? atof(argv[2]) : 30.0;
  long long iters_per_restart = argc>3? atoll(argv[3]) : 3000000;
  rs = seed*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=88172645463325252ULL;
  int64_t bestE=INT64_MAX; static int32_t bestx[N];
  // try loading existing solution
  FILE*fi=fopen("solution.txt","r");
  int loaded=0;
  if(fi){ int c,k=0; while((c=fgetc(fi))!=EOF && k<N){ if(c=='+'){X[k++]=1;} else if(c=='-'){X[k++]=-1;} } fclose(fi);
    if(k==N){ loaded=1; computeH(); Ecur=computeE(); fprintf(stderr,"loaded E=%lld direct=%lld\n",(long long)Ecur,(long long)directE());
      bestE=Ecur; memcpy(bestx,X,sizeof(X)); } }
  clock_t t0=clock();
  int tenure_base=15;
  long long r=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    r++;
    if(!(loaded && r==1)){
      for(int i=0;i<N;i++) X[i]=(rnd()&1)?1:-1;
      computeH(); Ecur=computeE();
    }
    int improved=1;
    while(improved){ improved=0;
      for(int i=0;i<N;i++){ int64_t dlt=-4LL*(int64_t)X[i]*(int64_t)H[i]; if(dlt<0){ flip(i); improved=1; } } }
    static int32_t tabu[N]; memset(tabu,0,sizeof(tabu));
    long long iter=0,stall=0; int64_t localbest=Ecur;
    while(iter<iters_per_restart){
      iter++;
      int besti=-1; int64_t bestd=0;
      for(int i=0;i<N;i++){
        int64_t dlt=-4LL*(int64_t)X[i]*(int64_t)H[i];
        if(tabu[i]>iter && !(Ecur+dlt<bestE)) continue;
        if(besti<0 || dlt<bestd){ bestd=dlt; besti=i; }
      }
      if(besti<0) besti=rndint(N);
      flip(besti);
      tabu[besti]=(int32_t)(iter+tenure_base+rndint(25));
      if(Ecur<localbest){ localbest=Ecur; stall=0; } else stall++;
      if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,X,sizeof(X)); writebest(X,bestE,"best2.txt"); }
      if(stall>4000){
        memcpy(X,bestx,sizeof(X));
        int k=2+rndint(8); for(int t=0;t<k;t++){ int idx=rndint(N); X[idx]=-X[idx]; }
        computeH(); Ecur=computeE(); localbest=Ecur; stall=0;
      }
      if(((iter&0xFFFFF)==0) && (double)(clock()-t0)/CLOCKS_PER_SEC > tl) break;
    }
  }
  fprintf(stderr,"FINAL restarts=%lld bestE=%lld direct=%lld\n",r,(long long)bestE,(long long)directE());
  // recompute direct for bestx
  memcpy(X,bestx,sizeof(X));
  fprintf(stderr,"best direct=%lld\n",(long long)directE());
  writebest(bestx,bestE,"best2.txt");
  return 0;
}
