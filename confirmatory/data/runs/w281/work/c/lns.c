#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int S[SZ], x[N+1], bestx[N+1];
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
long long calcE(void){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}
  return e;
}
void fillS(int upto){ /* fill S for j<upto */
  for(int d=1;d<=N;d++){int t=0;int km=K[d];for(int m=1;m<=km;m++){if(m*d>=upto)break;t+=x[m*d];S[off[d]+m]=t;}}
}
/* greedy from j0, noise p */
void greedy(int j0,double p){
  for(int j=j0;j<=N;j++){
    double c1=0,c2=0;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int s=(m==1)?0:S[off[d]+m-1];
      c1+=(s+1.0)*(s+1.0);c2+=(s-1.0)*(s-1.0);}
    int v;
    if(p>0 && (xr()%1000000)<(unsigned long long)(p*1000000)) v=(xr()&1)?1:-1;
    else if(c1<c2)v=1; else if(c2<c1)v=-1; else v=(xr()&1)?1:-1;
    x[j]=v;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;S[off[d]+m]=(m==1?0:S[off[d]+m-1])+v;}
  }
}
int main(int argc,char**argv){
  build();
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+31:31;
  long long iters=argc>2?atoll(argv[2]):2000000;
  double p=argc>3?atof(argv[3]):0.0;
  const char* init=argc>4?argv[4]:0; const char* out=argc>5?argv[5]:"lnsbest.txt";
  if(init){FILE*f=fopen(init,"r");if(!f)return 1;char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N)return 1;}
  else for(int j=1;j<=N;j++)x[j]=(xr()&1)?1:-1;
  E=calcE(); best=E; memcpy(bestx,x,sizeof(x));
  static int savex[N+1];
  for(long long it=0;it<iters;it++){
    int j0=1+rnd(N);
    memcpy(savex+j0,x+j0,(N+1-j0)*sizeof(int));
    fillS(j0);
    greedy(j0,p);
    long long e2=calcE();
    if(e2<=E){E=e2; if(E<best){best=E;memcpy(bestx,x,sizeof(x));}}
    else {memcpy(x+j0,savex+j0,(N+1-j0)*sizeof(int));}
    if((it%2000000)==1999999){fprintf(stderr,"it %lld E %lld best %lld\n",it,E,best);
      FILE*f=fopen(out,"w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);}
  }
  printf("BEST %lld E %lld\n",best,E);
  FILE*f=fopen(out,"w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
