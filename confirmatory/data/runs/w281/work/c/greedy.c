#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int x[N+1];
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
  build(); rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+7:7;
  int mode=argc>2?atoi(argv[2]):0;
  static int S[SZ];
  for(int j=1;j<=N;j++){
    /* compute cur[d] = S(d, j/d - 1) for d|j */
    long long c1=0,c2=0;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int s=(m==1)?0:S[off[d]+m-1];c1+=(long long)(s+1)*(s+1);c2+=(long long)(s-1)*(s-1);}
    int v;
    if(c1<c2)v=1; else if(c2<c1)v=-1; else v=(xr()&1)?1:-1;
    if(mode==1 && c1==c2) v=(xr()&1)?1:-1;
    x[j]=v;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;S[off[d]+m]=(m==1?0:S[off[d]+m-1])+v;}
  }
  printf("E %lld\n",naive());
  FILE*f=fopen("greedy.txt","w");for(int j=1;j<=N;j++)fputc(x[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
}
