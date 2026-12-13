#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1];
static long long energy(void){
  long long E=0; int d,m,t;
  for(d=1;d<=N;d++){ t=0; for(m=1;m<=N/d;m++){ t+=x[m*d]; E+=(long long)t*t; } }
  return E;
}
int main(int argc,char**argv){
  int M = argc>1?atoi(argv[1]):20000;
  int nph = argc>2?atoi(argv[2]):1;
  long long best=1LL<<60; double besta=0,bestph=0; int k,p,i;
  for(p=0;p<nph;p++){
    double ph = (double)p/nph;
    for(k=1;k<M;k++){
      double a=(double)k/M;
      for(i=1;i<=N;i++){ double v=floor((i-1)*a+ph); x[i]=((long long)v&1)?-1:1; }
      long long E=energy();
      if(E<best){best=E;besta=a;bestph=ph;}
    }
  }
  printf("best %lld alpha %.8f phase %.6f\n",best,besta,bestph);
  for(i=1;i<=N;i++){ double v=floor((i-1)*besta+bestph); x[i]=((long long)v&1)?-1:1; }
  FILE*f=fopen("rot_best.txt","w"); for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
