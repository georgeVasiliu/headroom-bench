#include <stdio.h>
#include <stdlib.h>
int N;
int main(int argc,char**argv){
  N=atoi(argv[1]);
  long long best=1LL<<62; unsigned long long bm=0;
  int x[64];
  for(unsigned long long m=0;m<(1ULL<<N);m++){
    for(int i=1;i<=N;i++) x[i]=(m>>(i-1))&1?1:-1;
    long long E=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=(long long)t*t;} if(E>=best)break; }
    if(E<best){best=E;bm=m;}
  }
  printf("N=%d opt=%lld x=",N,best);
  for(int i=1;i<=N;i++) printf("%c",((bm>>(i-1))&1)?'+':'-');
  printf("\n");
  for(int d=1;d<=N;d++){ int t=0,e=0; for(int i=d;i<=N;i+=d){t+=((bm>>(i-1))&1)?1:-1; e+=t*t;} printf("d=%d:%d ",d,e); }
  printf("\n");
  return 0;
}
