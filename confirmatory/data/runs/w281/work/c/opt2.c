#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int S[SZ], x[N+1], bestx[N+1], savex[N+1];
int divs[N+1][24], ndiv[N+1];
long long E,best;
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
long long calcE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}return e;}
long long pass(int j0,int p){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;int lim=(j0-1)/d;for(int m=1;m<=lim;m++){t+=x[m*d];S[off[d]+m]=t;e+=(long long)t*t;}}
  for(int j=j0;j<=N;j++){
    int s=0;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;if(m>1)s+=S[off[d]+m-1];}
    int v;
    if(p>0 && (int)(xr()%1000)<p) v=(xr()&1)?1:-1;
    else if(s>0)v=-1; else if(s<0)v=1; else v=(xr()&1)?1:-1;
    x[j]=v;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int t=(m==1?0:S[off[d]+m-1])+v;S[off[d]+m]=t;e+=(long long)t*t;}
  }
  return e;
}
int main(int argc,char**argv){
  build();
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+31:31;
  long long lnsit=argc>2?atoll(argv[2]):1000000;
  int p=argc>3?atoi(argv[3]):0;
  double T0=argc>4?atof(argv[4]):20.0, T1=argc>5?atof(argv[5]):0.3;
  const char* init=argc>6?argv[6]:0; const char* out=argc>7?argv[7]:"o2best.txt";
  if(init){FILE*f=fopen(init,"r");if(!f)return 1;char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N)return 1;}
  else for(int j=1;j<=N;j++)x[j]=(xr()&1)?1:-1;
  E=calcE();best=E;memcpy(bestx,x,sizeof(x));
  double T=T0,cool=pow(T1/T0,1.0/(double)lnsit);
  for(long long it=0;it<lnsit;it++){
    int j0=1+rnd(N);
    memcpy(savex+j0,x+j0,(N+1-j0)*sizeof(int));
    long long e2=pass(j0,p);
    if(e2<=E || (xr()%1000000)<(unsigned long long)(exp(-(double)(e2-E)/T)*1000000.0)){
      E=e2; if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    } else memcpy(x+j0,savex+j0,(N+1-j0)*sizeof(int));
    T*=cool;
  }
  printf("BEST %lld\n",best);
  FILE*f=fopen(out,"w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
