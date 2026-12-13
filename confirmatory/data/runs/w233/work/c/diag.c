#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int n_d[N+2], off[N+2];
static int *S; static int x[N+2];
static int ndiv[N+2], divs[N+2][40];
static long long E;
static void build(){
  for(int d=1;d<=N;d++) n_d[d]=N/d;
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+n_d[d]+1;
  S=malloc(sizeof(int)*(off[N+1]+2));
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int k=d;k<=N;k+=d) divs[k][ndiv[k]++]=d;
}
static void setx(){
  for(int d=1;d<=N;d++){int *s=S+off[d];int t=0;for(int m=1;m<=n_d[d];m++){t+=x[d*m];s[m]=t;}}
  E=0; for(int d=1;d<=N;d++){int *s=S+off[d];for(int m=1;m<=n_d[d];m++) E+=(long long)s[m]*s[m];}
}
static long long flip(int k,int apply){
  int xk=x[k]; long long delta=0; int *dv=divs[k], nd=ndiv[k];
  for(int q=0;q<nd;q++){int d=dv[q];int j=k/d;int nm=n_d[d];int *s=S+off[d];
    for(int m=j;m<=nm;m++){delta+=-4LL*xk*s[m]+4; if(apply)s[m]-=2*xk;}}
  if(apply){x[k]=-xk;E+=delta;}
  return delta;
}
static long long gcdll(long long a,long long b){while(b){long long t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  build();
  FILE*f=fopen(argv[1],"r"); char buf[10000]; int n=0;
  while(fscanf(f,"%s",buf)==1){for(char*p=buf;*p;p++){if(*p=='+'||*p=='-'){if(n<N){x[++n]=*p=='+'?1:-1;}}}}
  fclose(f); setx(); printf("E=%lld n=%d\n",E,n);
  // single flip deltas
  int hist[21]={0}; int cnt=0; long long mind=1LL<<60; int bestk=0;
  for(int k=1;k<=N;k++){long long d=flip(k,0); if(d<mind){mind=d;bestk=k;} int b=d<0?0:(d>20?20:(int)d); hist[b]++; if(d==0)cnt++;}
  printf("best single delta %lld at %d; zeros=%d; hist(0..20):",mind,bestk,cnt);
  for(int i=0;i<=20;i++)printf(" %d",hist[i]); printf("\n");
  // best pair (sampled full sweep) 
  long long bp=1LL<<60; int bk=0,bl=0;
  for(int a=1;a<=N;a++) for(int b=a+1;b<=N;b++){
    long long dl=flip(a,0)+flip(b,0);
    long long g=gcdll(a,b);
    // cross term 8*x_a*x_b*sum_{d|g}(n_d - max(a/d,b/d)+1)
    long long cr=0;
    for(int q=0;q<ndiv[(int)g];q++){int d=divs[(int)g][q];int ma=a/d> b/d?a/d:b/d; cr+=n_d[d]-ma+1;}
    dl += 8LL*x[a]*x[b]*cr;
    if(dl<bp){bp=dl;bk=a;bl=b;}
  }
  printf("best pair delta %lld at (%d,%d)\n",bp,bk,bl);
  return 0;
}
