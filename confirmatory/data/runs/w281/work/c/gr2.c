#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
  build(); int trials=argc>1?atoi(argv[1]):100; double alpha=argc>2?atof(argv[2]):1.0;
  static int S[SZ];
  long long best=1LL<<60;
  for(int t=0;t<trials;t++){
    rs=(t+1)*2654435761ULL+7;
    for(int j=1;j<=N;j++){
      double c1=0,c2=0;
      for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int s=(m==1)?0:S[off[d]+m-1];
        double w=1.0; for(int k=0;k<(int)(alpha*10);k++) w*=1.0; /*placeholder*/
        c1+=(s+1.0)*(s+1.0);c2+=(s-1.0)*(s-1.0);}
      int v; if(c1<c2-1e-12)v=1; else if(c2<c1-1e-12)v=-1; else v=(xr()&1)?1:-1;
      x[j]=v;
      for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;S[off[d]+m]=(m==1?0:S[off[d]+m-1])+v;}
    }
    long long e=naive();
    if(e<best){best=e;memcpy(bx,x,sizeof(x));}
  }
  printf("BESTGREEDY %lld\n",best);
  FILE*f=fopen("greedy_best.txt","w");for(int j=1;j<=N;j++)fputc(bx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
}
