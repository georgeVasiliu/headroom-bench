#include <stdio.h>
#include <math.h>
#define N 650
static int x[N+1];
static long long energy(void){
  long long E=0;
  for(int d=1;d<=N;d++){long long t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=t*t;}}
  return E;
}
int main(){
  long long best=1LL<<60; double ba=0; int cnt=0;
  int M=200000;
  for(int k=1;k<=M;k++){
    double a=2.0*k/M;
    for(int i=1;i<=N;i++){double v=floor(i*a); x[i]=((long long)v&1)?-1:1;}
    long long e=energy();
    if(e<best){best=e;ba=a;}
  }
  printf("sturmian best E=%lld at alpha=%.7f  score=%lld\n",best,ba,1000000000LL/best);
  // also try with phase / different forms
  for(int i=1;i<=N;i++){x[i]=(1&(long long)floor(i*ba))?-1:1;}
  FILE*f=fopen("sturm.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
