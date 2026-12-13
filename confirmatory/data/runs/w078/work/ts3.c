#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
static int32_t W[N*N], D[N], H[N], X[N], DL[N];
static int64_t Ecur;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }
static int64_t computeE(void){ int64_t e=0; for(int i=0;i<N;i++) e+=D[i];
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) e+=2LL*W[i*N+j]*(int64_t)X[i]*X[j]; return e; }
static int64_t directE(void){ int64_t E=0; for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i-1]; E+=(int64_t)t*t; } } return E; }
static void computeH(void){ for(int i=0;i<N;i++){ int32_t s=0; const int32_t*r=W+i*N; for(int j=0;j<N;j++) s+=r[j]*X[j]; H[i]=s; } }
static void flip(int i){ int32_t xi=X[i]; X[i]=-xi; int32_t d=-2*xi; int32_t*r=W+i*N;
  for(int j=0;j<N;j++) H[j]+=r[j]*d; Ecur += -4LL*(int64_t)xi*(int64_t)H[i]; }
int main(int argc,char**argv){
  static int32_t divs[N+1][32]; static int nd[N+1];
  for(int i=1;i<=N;i++){ nd[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][nd[i]++]=d; }
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
    if(i==j){ int64_t s=0; for(int k=0;k<nd[i];k++){ int d=divs[i][k]; s += N/d - i/d + 1; } D[i-1]=(int32_t)s; }
    else { int a=i,b=j,g; while(b){ g=a%b; a=b; b=g; } g=a; int64_t s=0; int mx=i>j?i:j;
      for(int k=0;k<nd[g];k++){ int d=divs[g][k]; s += N/d - mx/d + 1; } W[(i-1)*N+(j-1)]=(int32_t)s; } }
  double tl = argc>1? atof(argv[1]) : 28.0;
  rs = (argc>2? (uint64_t)atoll(argv[2]) : 7)*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=88172645463325252ULL;
  int64_t bestE=INT64_MAX; static int32_t bestx[N];
  FILE*fi=fopen("best2.txt","r"); int k=0,c;
  if(fi){ while((c=fgetc(fi))!=EOF && k<N){ if(c=='+') X[k++]=1; else if(c=='-') X[k++]=-1; } fclose(fi); }
  if(k!=N){ for(int i=0;i<N;i++) X[i]=(rnd()&1)?1:-1; }
  computeH(); Ecur=computeE(); bestE=Ecur; memcpy(bestx,X,sizeof(X));
  fprintf(stderr,"start E=%lld\n",(long long)bestE);
  clock_t t0=clock(); long long kicks=0,iters=0;
  static int32_t tabu[N];
  int64_t localbest=Ecur; long long stall=0; long long iter=0;
  memset(tabu,0,sizeof(tabu));
  int tenure_base=12;
  for(;;){
    iter++; iters++;
    // deltas
    for(int i=0;i<N;i++) DL[i] = -4*X[i]*H[i];
    int besti=-1; int32_t bestd=0;
    for(int i=0;i<N;i++){ if(tabu[i]>iter && !(Ecur+(int64_t)DL[i]<bestE)) continue;
      if(besti<0 || DL[i]<bestd){ bestd=DL[i]; besti=i; } }
    if(besti<0) besti=rndint(N);
    flip(besti);
    tabu[besti]=(int32_t)(iter+tenure_base+rndint(20));
    if(Ecur<localbest){ localbest=Ecur; stall=0; } else stall++;
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,X,sizeof(X));
      FILE*f=fopen("best3.txt","w"); for(int i=0;i<N;i++) fputc(X[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
      fprintf(stderr,"it=%lld E=%lld\n",iters,(long long)bestE); }
    if(stall>3000){
      kicks++;
      memcpy(X,bestx,sizeof(X));
      int kk = 3+rndint(10); if(kicks%40==0) kk = 20+rndint(40);
      for(int t=0;t<kk;t++){ int idx=rndint(N); X[idx]=-X[idx]; }
      computeH(); Ecur=computeE(); localbest=Ecur; stall=0; memset(tabu,0,sizeof(tabu));
    }
    if((iter&0x3FFF)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
  }
  memcpy(X,bestx,sizeof(X));
  fprintf(stderr,"DONE iters=%lld kicks=%lld bestE=%lld direct=%lld\n",iters,kicks,(long long)bestE,(long long)directE());
  FILE*f=fopen("best3.txt","w"); for(int i=0;i<N;i++) fputc(X[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
