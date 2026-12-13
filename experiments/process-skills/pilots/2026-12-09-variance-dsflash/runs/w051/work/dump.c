#include <stdio.h>
#include <stdlib.h>
#define N 650
int x[N+1];
int main(int argc,char**argv){
  int mode=atoi(argv[1]);
  for(int i=1;i<=N;i++) x[i]=1;
  if(mode==1){ for(int i=1;i<=N;i++){ int b=__builtin_popcount(i-1); x[i]=(b&1)?-1:1; } }
  else if(mode==2){ for(int i=1;i<=N;i++){ int n=i,c=0; for(int p=2;(long long)p*p<=n;p++) while(n%p==0){n/=p;c++;} if(n>1)c++; x[i]=(c&1)?-1:1; } }
  else if(mode==3){ int r[N+1]; r[0]=1; for(int i=1;i<=N;i++){ if(i%2==0) r[i]=r[i/2]; else r[i]= ((i/2)&1)? -r[i/2] : r[i/2]; } for(int i=1;i<=N;i++) x[i]=r[i-1]; }
  for(int i=1;i<=N;i++) putchar(x[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
