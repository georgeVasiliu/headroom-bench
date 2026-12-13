#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int x[N+1],bx[N+1];
int divs[N+1][24], ndiv[N+1];
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
long long naive(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}return e;}
int main(int argc,char**argv){
  build(); int trials=argc>1?atoi(argv[1]):1000; double beta=argc>2?atof(argv[2]):0.0; double pnoise=argc>3?atof(argv[3]):0.0;
  static int S[SZ];
  long long best=1LL<<60;
  for(int t=0;t<trials;t++){
    rs=(t+1)*2654435761ULL+7;
    for(int j=1;j<=N;j++){
      double c1=0,c2=0;
      for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int s=(m==1)?0:S[off[d]+m-1];
        double w=1.0+beta*(K[d]-m);
        c1+=w*(s+1.0)*(s+1.0);c2+=w*(s-1.0)*(s-1.0);}
      int v;
      if((xr()%1000000)<(unsigned long long)(pnoise*1000000)) v=(xr()&1)?1:-1;
      else if(c1<c2-1e-12)v=1; else if(c2<c1-1e-12)v=-1; else v=(xr()&1)?1:-1;
      x[j]=v;
      for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;S[off[d]+m]=(m==1?0:S[off[d]+m-1])+v;}
    }
    long long e=naive();
    if(e<best){best=e;memcpy(bx,x,sizeof(x));}
  }
  printf("beta %.2f pnoise %.2f BEST %lld\n",beta,pnoise,best);
  if(argc>4){FILE*f=fopen(argv[4],"w");for(int j=1;j<=N;j++)fputc(bx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);}
}
