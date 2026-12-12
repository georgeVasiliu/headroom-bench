#include <stdio.h>
#include <stdlib.h>
#define N 178
int main(){ int a[N]; long long st=12345;
 for(int t=0;t<3;t++){
  for(int i=0;i<N/2;i++){ st=st*6364136223846793005ULL+1; int v=(st>>33)&1?1:-1; a[i]=v; a[N-1-i]=-v; }
  long long E=0, Eodd=0, Eeven=0; int nzodd=0,nzeven=0;
  for(int k=1;k<N;k++){ long long s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; E+=s*s; if(k%2){Eodd+=s*s; if(s)nzodd++;} else {Eeven+=s*s; if(s)nzeven++;} }
  printf("antisym: E=%lld Eodd=%lld Eeven=%lld nzodd=%d nzeven=%d\n",E,Eodd,Eeven,nzodd,nzeven);
 }
 for(int t=0;t<3;t++){
  for(int i=0;i<N;i++){ st=st*6364136223846793005ULL+1; a[i]=(st>>33)&1?1:-1; }
  long long E=0,Eodd=0,Eeven=0;
  for(int k=1;k<N;k++){ long long s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; E+=s*s; if(k%2)Eodd+=s*s; else Eeven+=s*s; }
  printf("random : E=%lld Eodd=%lld Eeven=%lld\n",E,Eodd,Eeven);
 }
 return 0;}
