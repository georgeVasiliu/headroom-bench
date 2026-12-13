#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int Q[SZ], g[N+1], cst[N+1], x[N+1];
int divs[N+1][24], ndiv[N+1];
long long E;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  for(int j=1;j<=N;j++){int c=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];c+=K[d]-j/d+1;}cst[j]=c;}
}
void full(void){
  static int S[SZ];
  E=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];S[off[d]+m]=t;E+=(long long)t*t;}}
  for(int d=1;d<=N;d++){int s=0;for(int m=K[d];m>=1;m--){s+=S[off[d]+m];Q[off[d]+m]=s;}}
  for(int j=1;j<=N;j++){g[j]=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];g[j]+=Q[off[d]+j/d];}}
}
void apply(int j,long long dj){
  int a=x[j];
  E+=dj;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q], m0=j/d, kd=K[d];
    for(int m=1;m<=kd;m++){int cnt=kd-(m>m0?m:m0)+1;int dec=2*a*cnt;Q[off[d]+m]-=dec;g[m*d]-=dec;}
  }
  x[j]=-a;
}
int main(int argc,char**argv){
  build();
  rs = argc>1? strtoull(argv[1],0,10)*2654435761ULL+12345 : 12345;
  long long steps = argc>2? atoll(argv[2]) : 20000000;
  int tenure = argc>3? atoi(argv[3]) : 15;
  if(argc>4){FILE*f=fopen(argv[4],"r");char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N){fprintf(stderr,"badinit\n");return 1;}}
  else for(int j=1;j<=N;j++)x[j]=(xr()&1)?1:-1;
  full();
  int bestx[N+1]; long long best=E; memcpy(bestx,x,sizeof(x));
  static int tabu[N+1];
  for(int j=0;j<=N;j++)tabu[j]=0;
  for(long long it=1;it<=steps;it++){
    int bj=-1; long long bd=0;
    for(int j=1;j<=N;j++){
      long long dj=4LL*cst[j]-4LL*x[j]*g[j];
      if(tabu[j]>it && !(E+dj<best)) continue;
      if(bj<0||dj<bd){bd=dj;bj=j;}
    }
    if(bj<0) continue;
    apply(bj,bd); tabu[bj]=it+tenure+rnd(8);
    if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    if((it%5000000)==0){fprintf(stderr,"it %lld E %lld best %lld\n",it,E,best);
      FILE*f=fopen("tsbest.txt","w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);}
  }
  full();
  printf("BEST %lld final %lld\n",best,E);
  FILE*f=fopen("tsbest.txt","w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
