#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N+2],C[N+2];
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static int deltaOne(int j){ int aj=a[j]; int t=0;
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s)t+=s*(s-aj*C[k]); } return 4*t; }
static void applyFlip(int j){ int aj=a[j];
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; C[k]+=-2*aj*s; } a[j]=-aj; }
int main(int argc,char**argv){
  int tmin=atoi(argv[1]), tmax=atoi(argv[2]);
  srand(5); for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; computeC();
  long long E=energy(); long long best=E;
  static int tabu[N+2]; memset(tabu,0,sizeof tabu);
  long long sumE=0; long long hist[20]; memset(hist,0,sizeof hist);
  for(int it=1;it<=600000;it++){
    int bj=-1,bd=0x7fffffff;
    for(int j=1;j<=N;j++){ int d=deltaOne(j); if(tabu[j]>it&&E+d>=best) continue;
      if(d<bd||(d==bd&&(rand()&1))){bd=d;bj=j;} }
    if(bj<0){bj=1+rand()%N;bd=deltaOne(bj);}
    applyFlip(bj); E+=bd; tabu[bj]=it+tmin+rand()%(tmax-tmin+1);
    if(E<best) best=E;
    sumE+=E;
    if(it%50000==0) printf("it=%d cur=%lld best=%lld avg=%lld\n",it,E,best,sumE/50000),sumE=0;
  }
  return 0; }
