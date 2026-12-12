#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 650
int x[N+1];
long long E(void){long long e=0;for(int d=1;d<=N;d++){int s=0;for(int i=d;i<=N;i+=d){s+=x[i];e+=(long long)s*s;}}return e;}
int main(){
  double best=1e18; double besta=0; int bestv=0;
  // variant 1: x_i = +1 if frac(i*a)<0.5 else -1, a rational k/1000
  for(int k=1;k<1000;k++){double a=k/1000.0;
    for(int i=1;i<=N;i++){double f=i*a; f-=floor(f); x[i]= f<0.5?1:-1;}
    long long e=E(); if(e<best){best=e;besta=a;bestv=1;}
  }
  printf("v1 best %lld at a=%.3f score %lld\n",(long long)best,besta,1000000000LL/(long long)best);
  // variant 2: x_i = (-1)^floor(i*a)
  best=1e18;
  for(int k=1;k<1000;k++){double a=k/1000.0;
    for(int i=1;i<=N;i++){double f=i*a; x[i]= ((long long)floor(f))%2? -1:1;}
    long long e=E(); if(e<best){best=e;besta=a;bestv=2;}
  }
  printf("v2 best %lld at a=%.3f score %lld\n",(long long)best,besta,1000000000LL/(long long)best);
  // variant 3: x_i=+1 if frac(i*a+b)<0.5 with b scan, a=k/1000
  best=1e18;
  for(int k=1;k<1000;k++){double a=k/1000.0;
    for(int bj=0;bj<10;bj++){double b=bj/10.0;
      for(int i=1;i<=N;i++){double f=i*a+b; f-=floor(f); x[i]= f<0.5?1:-1;}
      long long e=E(); if(e<best){best=e;besta=a+0.001*bj;bestv=3;}
    }}
  printf("v3 best %lld at a=%.3f score %lld\n",(long long)best,besta,1000000000LL/(long long)best);
  // irrationals for v1
  double al[]={sqrt(2)-1,sqrt(3)-1,(sqrt(5)-1)/2,3-sqrt(2),sqrt(7)-2,2-sqrt(3),M_PI-3,M_E-2,sqrt(11)-3,sqrt(13)-3};
  for(int t=0;t<10;t++){double a=al[t];
    for(int i=1;i<=N;i++){double f=i*a; f-=floor(f); x[i]= f<0.5?1:-1;}
    long long e=E(); printf("irr v1 a=%.6f E=%lld score %lld\n",a,e,1000000000LL/e);
  }
  return 0;
}
