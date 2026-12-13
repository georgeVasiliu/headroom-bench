#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int n=N;
static signed char a[N], b[3*N+10]; static int C[N], T[N], tabu[N];
static inline uint64_t rnd(uint64_t*s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline int rn(uint64_t*s,int m){return (int)((rnd(s)>>33)%(uint32_t)m);}
static void setup(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=s;}
  for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){if(j+k<n&&j-k>=0)s+=b[n+j+k]*b[n+j-k];}T[j]=s;} }
static int energy(){int E=0;for(int k=1;k<n;k++)E+=C[k]*C[k];return E;}
static void flip2(int j){int old=a[j],base=n+j;
  for(int k=1;k<n;k++){int t=b[base+k]+b[base-k];C[k]-=2*old*t;}
  a[j]=-old;b[base]=-old;
  for(int jj=0;jj<n;jj++){if(jj!=j){int o=2*jj-j;if(o>=0&&o<n)T[jj]+=-2*old*a[o];}}}
int main(int argc,char**argv){
  uint64_t s=argc>1?strtoull(argv[1],0,10):1; long iters=argc>2?atol(argv[2]):1000000;
  int ttlo=argc>3?atoi(argv[3]):10, tthi=argc>4?atoi(argv[4]):25;
  for(int i=0;i<n;i++)a[i]=(rnd(&s)>>40)&1?1:-1;
  setup(); int E=energy(); int bestE=E;
  int *G=malloc(sizeof(int)*N);
  long it=0; long lastimp=0;
  for(it=0;it<iters;it++){
    for(int j=0;j<n;j++){int base=n+j,g=0;for(int k=1;k<n;k++)g+=C[k]*(b[base+k]+b[base-k]);G[j]=g;}
    int bd=1<<30,bj=-1;
    for(int j=0;j<n;j++){int d=-4*a[j]*G[j]+4*(n-1)+8*T[j]; if(tabu[j]<=it||E+d<bestE){if(d<bd){bd=d;bj=j;}}}
    if(bj<0){bd=1<<30;for(int j=0;j<n;j++){int d=-4*a[j]*G[j]+4*(n-1)+8*T[j];if(d<bd){bd=d;bj=j;}}}
    flip2(bj); E+=bd; tabu[bj]=it+ttlo+rn(&s,tthi-ttlo+1);
    if(it%200000==0){ setup(); int Et=energy(); if(Et!=E){printf("MISMATCH at %ld E=%d Et=%d\n",it,E,Et);} }
    if(E<bestE){bestE=E;lastimp=it;}
  }
  printf("iters=%ld best=%d lastimp=%ld\n",iters,bestE,lastimp);
  return 0;}
