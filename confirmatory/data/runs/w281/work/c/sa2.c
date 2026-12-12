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
static unsigned long long rs=12345;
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
  int a=x[j]; E+=dj;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q], m0=j/d, kd=K[d];
    for(int m=1;m<=kd;m++){int cnt=kd-(m>m0?m:m0)+1;int dec=2*a*cnt;Q[off[d]+m]-=dec;g[m*d]-=dec;}
  }
  x[j]=-a;
}
int main(int argc,char**argv){
  build();
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+99:99;
  long long iters=argc>2?atoll(argv[2]):10000000;
  double T0=argc>3?atof(argv[3]):50.0, T1=argc>4?atof(argv[4]):0.5;
  const char* init=argc>5?argv[5]:0; const char* out=argc>6?argv[6]:"sa2best.txt";
  if(init){FILE*f=fopen(init,"r");if(!f){fprintf(stderr,"noinit\n");return 1;}char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N){fprintf(stderr,"badinit %d\n",k);return 1;}}
  else for(int j=1;j<=N;j++)x[j]=(xr()&1)?1:-1;
  full();
  long long best=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  double T=T0, cool=pow(T1/T0,1.0/(double)iters);
  for(long long it=0;it<iters;it++){
    int j=1+rnd(N);
    long long dj=4LL*cst[j]-4LL*x[j]*g[j];
    if(dj<=0 || (xr()%1000000)<(unsigned long long)(exp(-(double)dj/T)*1000000.0)){
      apply(j,dj);
      if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    }
    T*=cool;
  }
  full();
  printf("BEST %lld\n",best);
  FILE*f=fopen(out,"w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
