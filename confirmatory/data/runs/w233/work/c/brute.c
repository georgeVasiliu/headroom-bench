#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N; int x[40];
long long best; int bx[40];
int main(int argc,char**argv){
  N=atoi(argv[1]);
  long long total=1LL<<N;
  best=1LL<<60;
  for(long long mask=0;mask<total;mask++){
    for(int i=1;i<=N;i++) x[i]= (mask>>(i-1))&1 ? 1:-1;
    long long e=0;
    for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t; if(e>=best)break;} if(e>=best)break;}
    if(e<best){best=e;memcpy(bx,x,sizeof(x));}
  }
  printf("N=%d best=%lld seq=",N,best);
  for(int i=1;i<=N;i++) putchar(bx[i]>0?'+':'-');
  printf("\n  byd:");
  for(int d=1;d<=N;d++){int t=0;long long s=0;for(int i=d;i<=N;i+=d){t+=bx[i];s+=(long long)t*t;} printf(" %d:%lld",d,s);}
  printf("\n");
  return 0;
}
