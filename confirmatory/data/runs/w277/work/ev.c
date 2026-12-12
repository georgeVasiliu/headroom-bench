#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
int x[N+1];
long long E(void){
  long long e=0;
  for(int d=1;d<=N;d++){int s=0;for(int i=d;i<=N;i+=d){s+=x[i];e+=(long long)s*s;}}
  return e;
}
int main(){
  // alternating
  for(int i=1;i<=N;i++) x[i]= (i%2)?1:-1;
  printf("alt %lld score %lld\n", E(), 1000000000LL/E());
  // thue morse
  for(int i=1;i<=N;i++) x[i]= (__builtin_popcount(i)%2)?-1:1;
  printf("thue %lld score %lld\n", E(), 1000000000LL/E());
  // rudin shapiro
  for(int i=1;i<=N;i++){unsigned v=i;int b=0;while(v){ b^= ((v&3)==3); v>>=1;} x[i]= b?-1:1;}
  printf("rudin %lld score %lld\n", E(), 1000000000LL/E());
  // random
  srand(1); for(int i=1;i<=N;i++) x[i]= (rand()&1)?1:-1;
  printf("rand %lld score %lld\n", E(), 1000000000LL/E());
  // liouville
  {int lam[N+1]; for(int i=1;i<=N;i++){int t=i,c=0;for(int p=2;p*p<=t;p++){while(t%p==0){t/=p;c++;}} if(t>1)c++; x[i]= (c%2)?-1:1;}
  printf("liouville %lld score %lld\n", E(), 1000000000LL/E());}
  // odd-count lower bound
  long long cnt=0; for(int d=1;d<=N;d++){int L=N/d; cnt += (L+1)/2;}
  printf("oddpairs %lld\n", cnt);
  return 0;
}
