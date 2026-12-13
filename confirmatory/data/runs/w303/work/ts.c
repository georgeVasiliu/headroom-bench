#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int A[N][N];
static int x[N];
static long long h[N], gain[N];
static int tabu[N];
static int L[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(unsigned)n);}
static long long energy(){
  long long E=0;
  for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=x[i];E+=t*t;}}
  return E;
}
static void build(){
  for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){
    int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int g=a;
    int s=0; int mx= i>j?i:j;
    for(int d=1;d<=g;d++) if(g%d==0) s+= L[d]-mx/d+1;
    A[i-1][j-1]=s;
  }
}
static void setx(const int*xx){
  memcpy(x,xx,sizeof(x));
  for(int i=0;i<N;i++){long long s=0;for(int j=0;j<N;j++)s+=(long long)A[i][j]*x[j];h[i]=s;}
  for(int i=0;i<N;i++) gain[i]=4LL*x[i]*h[i]-4LL*A[i][i];
  memset(tabu,0,sizeof(tabu));
}
static void flip(int i){
  x[i]=-x[i];
  for(int j=0;j<N;j++) h[j]+=2LL*x[i]*A[j][i];
  for(int j=0;j<N;j++) gain[j]=4LL*x[j]*h[j]-4LL*A[j][j];
}
int main(int argc,char**argv){
  build();
  long long iters=atoll(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int tenure=atoi(argv[3]);
  rs^=seed*2654435761ULL+12345;
  int bestx[N]; long long bestE;
  // read init from file if given
  FILE*f0=fopen("cur.txt","r");
  if(f0){char buf[4096]; if(fgets(buf,4096,f0)){int k=0;for(char*p=buf;*p;p++){if(*p=='+'||*p=='-'){x[k++]=(*p=='+')?1:-1; if(k==N)break;}}} fclose(f0);}
  else { for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1; }
  setx(x);
  bestE=energy(); memcpy(bestx,x,sizeof(x));
  long long cur=bestE;
  long long lastImp=0;
  for(long long it=1;it<=iters;it++){
    // pick best non-tabu gain
    int bi=-1; long long bg=-(1LL<<60);
    for(int i=0;i<N;i++){
      if(tabu[i]<=it || gain[i]>bg /*aspiration*/){
        if(gain[i]>bg){bg=gain[i];bi=i;}
      }
    }
    // aspiration: if tabu but would improve best, allow
    if(bi<0) bi=rndn(N);
    cur-=gain[bi];
    flip(bi);
    tabu[bi]=it+tenure+rndn(tenure);
    if(cur<bestE){bestE=cur;memcpy(bestx,x,sizeof(x));lastImp=it;}
    // perturbation if stuck
    if(it-lastImp> 20000+10*N){
      memcpy(x,bestx,sizeof(x)); setx(x); cur=bestE;
      int k=3+rndn(8);
      for(int t=0;t<k;t++){int i=rndn(N);cur-=gain[i];flip(i);}
      lastImp=it;
    }
  }
  // final greedy from best
  memcpy(x,bestx,sizeof(x)); setx(x);
  int imp=1;
  while(imp){imp=0;for(int i=0;i<N;i++){if(gain[i]>0){flip(i);imp=1;}}}
  long long E=energy();
  printf("%lld\n",E);
  FILE*f=fopen("best_ts.txt","a");
  for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  FILE*g=fopen("cur.txt","w");
  for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  return 0;
}
